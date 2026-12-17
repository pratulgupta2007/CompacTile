// TessLocate Clade-Run Production Benchmark Driver ("TLV4" vs "TLV3" Flat vs Pufferfish2 dense)
// Supports build, standalone rss, co-rotated locate/count/absent, and co-rotated exact deferred diagonal voting
// (radix/hash/stream + --seed-cap) for any odd k in [11, 31], with 100% exact verification.
#include "clade_origins.hpp"
#include <filesystem>
#include <iomanip>
#include <map>
#include <tuple>

using namespace tessv2;

struct WeightedVote {
    V key;
    U count;
    U _pad;
    bool operator<(const WeightedVote& o) const { return key < o.key; }
};
static_assert(sizeof(WeightedVote) == 16, "WeightedVote ABI must match Rust #[repr(C)]");

#ifndef NO_PF2
extern "C" {
void dense_close(void*);
void* dense_open(const char*);
size_t dense_count_u64_k(const void*, uint64_t, size_t);
void dense_buffer_u64_k(const void*, uint64_t, size_t, void*, Hit* (*)(void*, size_t));
uint8_t dense_unitig_query_u64_k(const void*, uint64_t, size_t, uint32_t*, uint32_t*, uint8_t*, uint32_t*);
size_t dense_project_votes_k(
    const void*, uint32_t, uint32_t, uint8_t, int32_t, uint32_t, size_t,
    void*, WeightedVote* (*)(void*, size_t));
size_t dense_project_votes_stream_k(
    const void*, uint32_t, uint32_t, uint8_t, int32_t, uint32_t, size_t,
    void*, void (*)(void*, const WeightedVote*, size_t));
}
#endif

static inline V code64_pf2(string_view s) {
    V w = 0;
    for (size_t i = s.size(); i-- > 0;) w = (w << 2) | V(base4(s[i]));
    return w;
}

static inline V hit_digest_step(V acc, const Hit& h) {
    V k = (V(h[0]) << 33) | (V(h[1]) << 1) | V(h[2] & 1u);
    k ^= k >> 30; k *= 0xbf58476d1ce4e5b9ULL;
    k ^= k >> 27; k *= 0x94d049bb133111ebULL;
    k ^= k >> 31;
    return (acc ^ k) * 1099511628211ULL;
}

static Hit* alloc_hits_pf(void* ctx, size_t n) { return static_cast<FastRawBuf<Hit>*>(ctx)->alloc_uninit(n); }
static WeightedVote* reserve_votes_pf(void* ctx, size_t add) { return static_cast<FastRawBuf<WeightedVote>*>(ctx)->reserve_append(add); }

static inline V pack_vote_key(U ref_id, int32_t diag, U strand) {
    return (V(ref_id) << 33) | (V(U(diag + 0x40000000)) << 1) | V(strand & 1u);
}

static vector<string> read_lines(const string& path, bool fasta = false) {
    ifstream in(path); if (!in) throw runtime_error("cannot open: " + path);
    vector<string> out; string l, cur; bool in_rec = false;
    while (getline(in, l)) {
        if (!l.empty() && l.back() == '\r') l.pop_back();
        if (l.empty()) continue;
        if (fasta) {
            if (l[0] == '>') { if (in_rec) { out.push_back(move(cur)); cur.clear(); } in_rec = true; }
            else { for (char& c : l) if (c >= 'a' && c <= 'z') c = char(c - 'a' + 'A'); cur += l; }
        } else out.push_back(move(l));
    }
    if (fasta && in_rec) out.push_back(move(cur));
    return out;
}

static vector<string> load_fastq_reads(const vector<string>& paths, size_t max_reads) {
    vector<string> reads;
    for (const auto& p : paths) {
        ifstream f(p); if (!f) throw runtime_error("cannot open fastq: " + p);
        string l1, l2, l3, l4;
        while (getline(f, l1) && getline(f, l2) && getline(f, l3) && getline(f, l4)) {
            if (!l2.empty() && l2.back() == '\r') l2.pop_back();
            for (char& c : l2) if (c >= 'a' && c <= 'z') c = char(c - 'a' + 'A');
            reads.push_back(move(l2));
            if (max_reads && reads.size() >= max_reads) return reads;
        }
    }
    return reads;
}

static void order_hits_span(Hit* data, size_t len, FastRawBuf<Hit>& scratch) {
    if (len <= 1) return;
    if (len < 512) { sort(data, data + len); return; }
    Hit* tmp = scratch.alloc_uninit(len);
    auto key_of = [](const Hit& h) -> V { return (V(h[0]) << 33) | (V(h[1]) << 1) | V(h[2] & 1u); };
    V all_or = 0, first_k = key_of(data[0]);
    for (size_t i = 1; i < len; ++i) all_or |= (key_of(data[i]) ^ first_k);
    if (!all_or) return;
    Hit *src = data, *dst = tmp;
    for (int sh = 0; sh < 64; sh += 10) {
        if (((all_or >> sh) & 1023ULL) == 0) continue;
        size_t cnt[1024] = {};
        for (size_t i = 0; i < len; ++i) ++cnt[(key_of(src[i]) >> sh) & 1023ULL];
        size_t sum = 0;
        for (size_t b = 0; b < 1024; ++b) { size_t c = cnt[b]; cnt[b] = sum; sum += c; }
        for (size_t i = 0; i < len; ++i) dst[cnt[(key_of(src[i]) >> sh) & 1023ULL]++] = src[i];
        swap(src, dst);
    }
    if (src != data) memcpy(data, src, len * sizeof(Hit));
}

static WeightedVote* radix_sort_votes(FastRawBuf<WeightedVote>& v, FastRawBuf<WeightedVote>& scratch) {
    size_t n = v.len; WeightedVote* cur = v.data;
    if (n < 256) { sort(cur, cur + n); return cur; }
    WeightedVote* tmp = scratch.alloc_uninit(n);
    V varying = 0, first = cur[0].key;
    for (size_t i = 0; i < n; ++i) varying |= (cur[i].key ^ first);
    for (unsigned shift = 0; shift < 64; shift += 11) {
        if (!((varying >> shift) & 2047ULL)) continue;
        array<size_t, 2048> offset{};
        for (size_t i = 0; i < n; ++i) ++offset[(cur[i].key >> shift) & 2047ULL];
        size_t total = 0;
        for (size_t& c : offset) { size_t next = total + c; c = total; total = next; }
        for (size_t i = 0; i < n; ++i) tmp[offset[(cur[i].key >> shift) & 2047ULL]++] = cur[i];
        swap(cur, tmp);
    }
    return cur;
}

struct HashVoteAgg {
    struct Slot { V key; U count; U gen; };
    vector<Slot> tab; vector<U> touched; U cur_gen = 1; unsigned shift = 48;
    HashVoteAgg() : tab(1u << 16, {0, 0, 0}) { touched.reserve(65536); }
    void rehash(size_t new_cap) {
        vector<Slot> nt(new_cap, {0, 0, 0});
        unsigned nshift = 64; for (size_t c = new_cap; c > 1; c >>= 1) --nshift;
        size_t mask = new_cap - 1;
        vector<U> ntouched; ntouched.reserve(touched.size() * 2);
        for (U old_idx : touched) {
            Slot s = tab[old_idx];
            size_t i = size_t((s.key * 11400714819323198485ULL) >> nshift);
            while (nt[i].gen == cur_gen) i = (i + 1) & mask;
            nt[i] = s; ntouched.push_back(U(i));
        }
        tab.swap(nt); touched.swap(ntouched); shift = nshift;
    }
    static inline V smix64(V x) {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
    void reset() {
        if (++cur_gen == 0) { for (auto& s : tab) s.gen = 0; cur_gen = 1; }
        touched.clear();
    }
    inline void add_one(V k, U w) {
        size_t cap = tab.size(), mask = cap - 1, limit = cap >> 1;
        size_t i = size_t((k * 11400714819323198485ULL) >> shift);
        while (true) {
            Slot& s = tab[i];
            if (s.gen != cur_gen) {
                s = {k, w, cur_gen}; touched.push_back(U(i));
                if (touched.size() > limit) rehash(cap << 1);
                return;
            }
            if (s.key == k) { s.count += w; return; }
            i = (i + 1) & mask;
        }
    }
    void add_chunk(const WeightedVote* src, size_t n) {
        for (size_t idx = 0; idx < n; ++idx) add_one(src[idx].key, src[idx].count);
    }
    V finish_commutative_hash() const {
        size_t nd = touched.size();
        if (nd == 0) return 14695981039346656037ULL;
        V hsum = 0, hxor = 0;
        for (size_t j = 0; j < nd; ++j) {
            const Slot& s = tab[touched[j]];
            V z = smix64(s.key ^ (V(s.count) * 0x9e3779b97f4a7c15ULL));
            hsum += z; hxor ^= z;
        }
        return smix64(hsum + V(nd)) ^ smix64(hxor ^ (V(nd) << 1));
    }
    void finish_to_vec(vector<pair<V, U>>& out) const {
        out.clear(); out.reserve(touched.size());
        for (U idx : touched) out.push_back({tab[idx].key, tab[idx].count});
        sort(out.begin(), out.end());
    }
    V collapse_and_hash_commutative(const FastRawBuf<WeightedVote>& v) {
        reset(); if (v.len) add_chunk(v.data, v.len); return finish_commutative_hash();
    }
};

static void flush_votes_stream_pf(void* ctx, const WeightedVote* ptr, size_t n) {
    static_cast<HashVoteAgg*>(ctx)->add_chunk(ptr, n);
}

static V collapse_and_hash_radix(FastRawBuf<WeightedVote>& v, FastRawBuf<WeightedVote>& scratch) {
    size_t n = v.len; if (n == 0) return 14695981039346656037ULL;
    WeightedVote* cur = radix_sort_votes(v, scratch);
    V hsum = 0, hxor = 0; size_t nd = 0, i = 0;
    while (i < n) {
        V k = cur[i].key; U cnt = cur[i].count; size_t j = i + 1;
        while (j < n && cur[j].key == k) { cnt += cur[j].count; ++j; }
        V z = HashVoteAgg::smix64(k ^ (V(cnt) * 0x9e3779b97f4a7c15ULL));
        hsum += z; hxor ^= z; ++nd; i = j;
    }
    return HashVoteAgg::smix64(hsum + V(nd)) ^ HashVoteAgg::smix64(hxor ^ (V(nd) << 1));
}

static void collapse_to_vec(FastRawBuf<WeightedVote>& v, FastRawBuf<WeightedVote>& scratch, vector<pair<V, U>>& out) {
    out.clear(); size_t n = v.len; if (n == 0) return;
    WeightedVote* cur = radix_sort_votes(v, scratch);
    size_t i = 0;
    while (i < n) {
        V k = cur[i].key; U cnt = cur[i].count; size_t j = i + 1;
        while (j < n && cur[j].key == k) { cnt += cur[j].count; ++j; }
        out.push_back({k, cnt}); i = j;
    }
}

static inline size_t project_chain_raw_flat(const IndexV2& idx, U id, int64_t tile_diag, U strand, U weight, FastRawBuf<WeightedVote>& out) {
    U b0 = idx.origins_begin[id], sp = idx.origins_rc_split[id], b1 = idx.origins_begin[id + 1];
    size_t n = size_t(b1 - b0);
    WeightedVote* dst = out.reserve_append(n);
    size_t k = 0;
    for (U j = b0; j < sp; ++j) {
        auto o = idx.origins[j];
        dst[k++] = {pack_vote_key(o[0], int32_t(int64_t(o[1]) + tile_diag), strand), weight, 0};
    }
    if (sp < b1) {
        int64_t rc_off = int64_t(idx.valid_starts[id]) - 1LL - tile_diag;
        U rstrand = strand ^ 1u;
        for (U j = sp; j < b1; ++j) {
            auto o = idx.origins[j];
            dst[k++] = {pack_vote_key(o[0], int32_t(int64_t(o[1]) + rc_off), rstrand), weight, 0};
        }
    }
    return n;
}

static inline size_t project_chain_stream_flat(const IndexV2& idx, U id, int64_t tile_diag, U strand, U weight, HashVoteAgg& agg) {
    U b0 = idx.origins_begin[id], sp = idx.origins_rc_split[id], b1 = idx.origins_begin[id + 1];
    size_t n = size_t(b1 - b0);
    WeightedVote buf[512]; size_t m = 0;
    for (U j = b0; j < sp; ++j) {
        auto o = idx.origins[j];
        buf[m++] = {pack_vote_key(o[0], int32_t(int64_t(o[1]) + tile_diag), strand), weight, 0};
        if (m == 512) { agg.add_chunk(buf, 512); m = 0; }
    }
    if (sp < b1) {
        int64_t rc_off = int64_t(idx.valid_starts[id]) - 1LL - tile_diag;
        U rstrand = strand ^ 1u;
        for (U j = sp; j < b1; ++j) {
            auto o = idx.origins[j];
            buf[m++] = {pack_vote_key(o[0], int32_t(int64_t(o[1]) + rc_off), rstrand), weight, 0};
            if (m == 512) { agg.add_chunk(buf, 512); m = 0; }
        }
    }
    if (m) agg.add_chunk(buf, m);
    return n;
}

struct UnitigHit {
    U ctg; int32_t diag; uint8_t fw; U rep_off; int32_t rep_p;
    bool operator<(const UnitigHit& o) const { return tie(ctg, fw, diag) < tie(o.ctg, o.fw, o.diag); }
    bool same_chain(const UnitigHit& o) const { return ctg == o.ctg && fw == o.fw && diag == o.diag; }
};

static double proc_status_mib(const char* field) {
    ifstream f("/proc/self/status");
    string ln;
    size_t flen = strlen(field);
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

static void extract_read_codes_k(const string& r, U klen, int step, vector<pair<int32_t, V>>& out_codes) {
    out_codes.clear();
    if (r.size() < klen) return;
    const V mask = (klen == 32) ? ~V(0) : ((V(1) << (2 * klen)) - 1ULL);
    if (step > 0) {
        V word = 0; U valid_run = 0;
        for (size_t i = 0; i < r.size(); ++i) {
            char c = r[i];
            if (c == 'A' || c == 'C' || c == 'G' || c == 'T') { word = ((word << 2) | base4(c)) & mask; ++valid_run; }
            else valid_run = 0;
            if (valid_run >= klen) {
                int32_t p = int32_t(i) - int32_t(klen) + 1;
                if (p % step == 0) out_codes.push_back({p, word});
            }
        }
        return;
    }
    int w = -step; vector<pair<int32_t, V>> valid; vector<V> hashes; V word = 0; U valid_run = 0;
    auto flush_run = [&]() {
        if (valid.empty()) return;
        int n = int(valid.size());
        if (n <= w) {
            int best = 0; for (int j = 1; j < n; ++j) if (hashes[j] < hashes[best]) best = j;
            out_codes.push_back(valid[best]);
        } else {
            int last_emitted = -1;
            for (int s = 0; s <= n - w; ++s) {
                int best = s; for (int j = s + 1; j < s + w; ++j) if (hashes[j] < hashes[best]) best = j;
                if (best != last_emitted) { out_codes.push_back(valid[best]); last_emitted = best; }
            }
        }
        valid.clear(); hashes.clear();
    };
    for (size_t i = 0; i < r.size(); ++i) {
        char c = r[i];
        if (c == 'A' || c == 'C' || c == 'G' || c == 'T') {
            word = ((word << 2) | base4(c)) & mask; ++valid_run;
            if (valid_run >= klen) {
                int32_t p = int32_t(i) - int32_t(klen) + 1;
                valid.push_back({p, word}); hashes.push_back(mix64(min(word, rev64(word, klen))));
            }
        } else { flush_run(); valid_run = 0; }
    }
    flush_run();
}

// Rolling 2-bit LSB-first encoder matching kmers::naive_impl::Kmer::from_u64 (A=0,C=1,G=2,T=3, s[0] in bits 0..1)
static void extract_read_codes_pf2_k(const string& r, U klen, int step, vector<pair<int32_t, V>>& out_codes) {
    out_codes.clear();
    if (r.size() < klen) return;
    const unsigned top_sh = 2u * (klen - 1u);
    if (step > 0) {
        V word = 0; U valid_run = 0;
        for (size_t i = 0; i < r.size(); ++i) {
            char c = r[i];
            if (c == 'A' || c == 'C' || c == 'G' || c == 'T') {
                word = (word >> 2) | (V(base4(c)) << top_sh);
                ++valid_run;
            } else {
                valid_run = 0;
            }
            if (valid_run >= klen) {
                int32_t p = int32_t(i) - int32_t(klen) + 1;
                if (p % step == 0) out_codes.push_back({p, word});
            }
        }
        return;
    }
    const V mask = (klen == 32) ? ~V(0) : ((V(1) << (2 * klen)) - 1ULL);
    int w = -step; vector<pair<int32_t, V>> valid; vector<V> hashes;
    V word_msb = 0, word_lsb = 0; U valid_run = 0;
    auto flush_run = [&]() {
        if (valid.empty()) return;
        int n = int(valid.size());
        if (n <= w) {
            int best = 0; for (int j = 1; j < n; ++j) if (hashes[j] < hashes[best]) best = j;
            out_codes.push_back(valid[best]);
        } else {
            int last_emitted = -1;
            for (int s = 0; s <= n - w; ++s) {
                int best = s; for (int j = s + 1; j < s + w; ++j) if (hashes[j] < hashes[best]) best = j;
                if (best != last_emitted) { out_codes.push_back(valid[best]); last_emitted = best; }
            }
        }
        valid.clear(); hashes.clear();
    };
    for (size_t i = 0; i < r.size(); ++i) {
        char c = r[i];
        if (c == 'A' || c == 'C' || c == 'G' || c == 'T') {
            V b = V(base4(c));
            word_msb = ((word_msb << 2) | b) & mask;
            word_lsb = (word_lsb >> 2) | (b << top_sh);
            ++valid_run;
            if (valid_run >= klen) {
                int32_t p = int32_t(i) - int32_t(klen) + 1;
                valid.push_back({p, word_lsb});
                hashes.push_back(mix64(min(word_msb, rev64(word_msb, klen))));
            }
        } else { flush_run(); valid_run = 0; }
    }
    flush_run();
}

static double median_val(vector<double> v) {
    sort(v.begin(), v.end()); size_t n = v.size();
    return (n % 2) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

static int cmd_build(int argc, char** argv) {
    if (argc < 7) { cerr << "usage: bench_clade build <clmt|cdc> <out.tlv4> <ref.fa> <k> <w> [param] [W_anchor=4096]\n"; return 2; }
    string mode = argv[2], out_p = argv[3], ref_p = argv[4];
    U klen = U(stoul(argv[5])), win = U(stoul(argv[6]));
    U param = (argc >= 8) ? U(stoul(argv[7])) : (mode == "clmt" ? 23u : 32u);
    U W_anc = (argc >= 9) ? U(stoul(argv[8])) : 4096u;
    bool use_ld = (argc >= 10) ? (stoi(argv[9]) != 0) : true;

    auto seqs = read_lines(ref_p, true);
    IndexV2 idx;
    idx.seed_length = klen; idx.window = win; idx.maximum = 256;
    if (mode == "clmt") { idx.rule = 3; idx.clmt_r = param; idx.clmt_s = 16; }
    else if (mode == "cdc") { idx.rule = 0; idx.minimum = param; idx.modulus = 16; }
    else throw runtime_error("unknown mode: " + mode);

    double t0 = now_s();
    idx.build(seqs);
    double t1 = now_s();
    CladeIndexV2 cidx;
    cidx.build_from_index(idx, U(seqs.size()), W_anc, use_ld);
    size_t bytes = cidx.save(out_p);
    double t2 = now_s();

    V tot_origins = idx.origins_begin.empty() ? 0 : idx.origins_begin.back();
    V tot_bp = 0; for (const auto& s : seqs) tot_bp += s.size();
    cout << fixed << setprecision(6)
         << "CLADE_BUILD mode=" << mode << " k=" << klen << " w=" << win << " param=" << param
         << " W_anc=" << W_anc << " ld=" << (use_ld ? 1 : 0)
         << " N=" << seqs.size() << " n_clusters=" << cidx.n_clusters_found << " M_anc=" << cidx.M
         << " flat_build_s=" << (t1 - t0) << " clade_enc_save_s=" << (t2 - t1) << " total_build_s=" << (t2 - t0)
         << " bytes=" << bytes << " bytes_mib=" << setprecision(3) << (double(bytes) / 1048576.0)
         << " build_hwm_mib=" << peak_vmhwm_mib()
         << " bits_per_bp=" << setprecision(4) << (double(bytes) * 8.0 / double(tot_bp))
         << " tiles=" << cidx.T << " origins=" << tot_origins << " anc_entries=" << cidx.anc_tab.size() << "\n";
    return 0;
}

static int cmd_rss(int argc, char** argv) {
    if (argc < 6) { cerr << "usage: bench_clade rss <clade|flat|pf2> <path> <k> <queries.txt> [--packed]\n"; return 2; }
    string arm = argv[2], path = argv[3]; U klen = U(stoul(argv[4])); string q_p = argv[5];
    bool packed = (argc >= 7 && string(argv[6]) == "--packed");
    auto queries = read_lines(q_p, false);

    double t0 = now_s(), load_s = 0, query_s = 0, load_rss_mib = -1.0; V total_hits = 0;
    if (arm == "clade") {
        CladeIndexV2 idx; idx.load(path, !packed); load_s = now_s() - t0; load_rss_mib = current_vmrss_mib();
        double t1 = now_s(); FastRawBuf<Hit> h, scratch;
        for (const auto& q : queries) {
            h.clear(); idx.find_both(code64(q), h);
            order_hits_span(h.data, h.len, scratch);
            total_hits += h.len;
        }
        query_s = now_s() - t1;
    } else if (arm == "flat") {
        IndexV2 idx; idx.load(path, !packed); load_s = now_s() - t0; load_rss_mib = current_vmrss_mib();
        double t1 = now_s(); vector<Hit> h; FastRawBuf<Hit> scratch;
        for (const auto& q : queries) {
            h.clear(); idx.find_both(code64(q), h);
            order_hits_span(h.data(), h.size(), scratch);
            total_hits += h.size();
        }
        query_s = now_s() - t1;
    }
#ifndef NO_PF2
    else if (arm == "pf2") {
        void* pf = dense_open(path.c_str()); load_s = now_s() - t0; load_rss_mib = current_vmrss_mib();
        double t1 = now_s(); FastRawBuf<Hit> pf_buf, scratch;
        for (const auto& q : queries) {
            pf_buf.len = 0; dense_buffer_u64_k(pf, code64_pf2(q), klen, &pf_buf, alloc_hits_pf);
            order_hits_span(pf_buf.data, pf_buf.len, scratch);
            total_hits += pf_buf.len;
        }
        query_s = now_s() - t1;
        dense_close(pf);
    }
#endif
    else throw runtime_error("unknown rss arm: " + arm);
    cout << fixed << setprecision(6)
         << "RSS_RUN arm=" << arm << " packed=" << (packed ? 1 : 0)
         << " load_s=" << load_s << " load_rss_mib=" << setprecision(3) << load_rss_mib
         << " peak_hwm_mib=" << peak_vmhwm_mib()
         << setprecision(6) << " query_s=" << query_s << " hits=" << total_hits << "\n";
    return 0;
}

static int cmd_locate(int argc, char** argv) {
    if (argc < 8) { cerr << "usage: bench_clade locate <clade.tlv4> <flat.idx> <pf2_dir_or_none> <k> <reps> <queries.txt> [absent.txt_or_none]\n"; return 2; }
    string cl_p = argv[2], fl_p = argv[3], pf2_p = argv[4];
    U klen = U(stoul(argv[5])); int reps = stoi(argv[6]);
    string q_p = argv[7], abs_p = (argc >= 9) ? argv[8] : "none";

    auto queries = read_lines(q_p, false);
    vector<string> abs_qs;
    if (abs_p != "none") abs_qs = read_lines(abs_p, false);

    double t0 = now_s(); CladeIndexV2 clade; clade.load(cl_p, true); double l_cl = now_s() - t0;
    t0 = now_s(); IndexV2 flat; flat.load(fl_p, true); double l_fl = now_s() - t0;
#ifndef NO_PF2
    bool have_pf = (pf2_p != "none"); void* pf = nullptr; double l_pf = 0;
    if (have_pf) { t0 = now_s(); pf = dense_open(pf2_p.c_str()); l_pf = now_s() - t0; }
#else
    bool have_pf = false; void* pf = nullptr; double l_pf = 0; (void)pf;
#endif

    // Exact verification across all queries & all arms + deterministic 64-bit hit digest
    FastRawBuf<Hit> hc, pf_buf, scratch; vector<Hit> hf;
    V total_hits = 0, hit_digest = 14695981039346656037ULL;
    for (size_t i = 0; i < queries.size(); ++i) {
        V qc = code64(queries[i]);
        hc.clear(); clade.find_both(qc, hc); sort(hc.data, hc.data + hc.len);
        hf.clear(); flat.find_both(qc, hf); sort(hf.begin(), hf.end());
        if (hc.len != hf.size() || (hc.len && memcmp(hc.data, hf.data(), hc.len * sizeof(Hit)) != 0))
            throw runtime_error("LOCATE verify mismatch CLADE vs FLAT on query " + to_string(i));
        if (clade.count_both(qc) != hc.len || flat.count_both(qc) != hf.size())
            throw runtime_error("COUNT verify mismatch on query " + to_string(i));
#ifndef NO_PF2
        if (have_pf) {
            V qpf = code64_pf2(queries[i]);
            pf_buf.len = 0; dense_buffer_u64_k(pf, qpf, klen, &pf_buf, alloc_hits_pf);
            sort(pf_buf.data, pf_buf.data + pf_buf.len);
            if (pf_buf.len != hc.len || (hc.len && memcmp(pf_buf.data, hc.data, hc.len * sizeof(Hit)) != 0))
                throw runtime_error("LOCATE verify mismatch CLADE vs PF2 on query " + to_string(i));
            if (dense_count_u64_k(pf, qpf, klen) != hc.len)
                throw runtime_error("COUNT verify mismatch CLADE vs PF2 on query " + to_string(i));
        }
#endif
        for (size_t j = 0; j < hc.len; ++j) hit_digest = hit_digest_step(hit_digest, hc.data[j]);
        total_hits += hc.len;
    }
    // Filter absent queries consistently (drop non-absent rather than regenerating, so all engines see identical sets!)
    size_t abs_dropped = 0;
    if (!abs_qs.empty()) {
        vector<string> clean; clean.reserve(abs_qs.size());
        for (size_t i = 0; i < abs_qs.size(); ++i) {
            V ac = code64(abs_qs[i]);
            V c1 = clade.count_both(ac), c2 = flat.count_both(ac);
            if (c1 != c2) throw runtime_error("ABSENT mismatch CLADE vs FLAT");
#ifndef NO_PF2
            if (have_pf && dense_count_u64_k(pf, code64_pf2(abs_qs[i]), klen) != c1) throw runtime_error("ABSENT mismatch PF2");
#endif
            if (c1 == 0) clean.push_back(abs_qs[i]);
            else ++abs_dropped;
        }
        abs_qs = move(clean);
    }
    cout << "LOCATE_VERIFY=PASS queries=" << queries.size() << " total_hits=" << total_hits
         << " hit_digest=" << hex << hit_digest << dec
         << " abs_verified=" << abs_qs.size() << " abs_dropped=" << abs_dropped
         << fixed << setprecision(6) << " load_clade=" << l_cl << " load_flat=" << l_fl << " load_pf2=" << l_pf << "\n";

    vector<string> arms = {"CLMT_clade", "CLMT_flat"};
    if (have_pf) arms.push_back("PF2_dense");

    auto run_one_arm = [&](const string& task, const string& arm) -> V {
        V sum = 0;
        if (task == "locate_sorted" || task == "locate_unsorted") {
            bool ds = (task == "locate_sorted");
            if (arm == "CLMT_clade") {
                for (const auto& q : queries) { hc.clear(); clade.find_both(code64(q), hc); if (ds) order_hits_span(hc.data, hc.len, scratch); sum += hc.len; }
            } else if (arm == "CLMT_flat") {
                for (const auto& q : queries) { hf.clear(); flat.find_both(code64(q), hf); if (ds) order_hits_span(hf.data(), hf.size(), scratch); sum += hf.size(); }
            }
#ifndef NO_PF2
            else if (arm == "PF2_dense") {
                for (const auto& q : queries) { pf_buf.len = 0; dense_buffer_u64_k(pf, code64_pf2(q), klen, &pf_buf, alloc_hits_pf); if (ds) order_hits_span(pf_buf.data, pf_buf.len, scratch); sum += pf_buf.len; }
            }
#endif
        } else if (task == "count") {
            if (arm == "CLMT_clade") { for (const auto& q : queries) sum += clade.count_both(code64(q)); }
            else if (arm == "CLMT_flat") { for (const auto& q : queries) sum += flat.count_both(code64(q)); }
#ifndef NO_PF2
            else if (arm == "PF2_dense") { for (const auto& q : queries) sum += dense_count_u64_k(pf, code64_pf2(q), klen); }
#endif
        } else if (task == "absent") {
            if (arm == "CLMT_clade") { for (const auto& q : abs_qs) sum += clade.count_both(code64(q)); }
            else if (arm == "CLMT_flat") { for (const auto& q : abs_qs) sum += flat.count_both(code64(q)); }
#ifndef NO_PF2
            else if (arm == "PF2_dense") { for (const auto& q : abs_qs) sum += dense_count_u64_k(pf, code64_pf2(q), klen); }
#endif
        }
        return sum;
    };

    auto run_task = [&](const string& task) {
        // 1 un-timed warmup pass across all arms
        for (const auto& arm : arms) {
            V ws = run_one_arm(task, arm);
            if (task == "absent" && ws != 0) throw runtime_error("ABSENT non-zero hits in warmup!");
            if (task != "absent" && ws != total_hits) throw runtime_error("HIT COUNT mismatch in warmup!");
        }
        map<string, vector<double>> times;
        for (int r = 0; r < reps; ++r) {
            vector<string> order = arms;
            rotate(order.begin(), order.begin() + (r % order.size()), order.end());
            for (const auto& arm : order) {
                double ts = now_s();
                V sum = run_one_arm(task, arm);
                times[arm].push_back(now_s() - ts);
                if (task == "absent" && sum != 0) throw runtime_error("ABSENT non-zero hits!");
                if (task != "absent" && sum != total_hits) throw runtime_error("HIT COUNT mismatch!");
            }
        }
        for (const auto& arm : arms) {
            double med = median_val(times[arm]);
            double ns = med * 1e9 / double(max<size_t>(1, task == "absent" ? abs_qs.size() : queries.size()));
            cout << fixed << setprecision(6) << "LOCATE_SUMMARY task=" << task << " arm=" << arm << " median_s=" << med << " ns_per_q=" << setprecision(2) << ns << "\n";
        }
    };
    run_task("locate_sorted");
    run_task("locate_unsorted");
    run_task("count");
    if (!abs_qs.empty()) run_task("absent");
#ifndef NO_PF2
    if (pf) dense_close(pf);
#endif
    return 0;
}

static int cmd_voting(int argc, char** argv) {
    if (argc < 10) { cerr << "usage: bench_clade voting <clade.tlv4> <flat.idx> <pf2_dir_or_none> <k> <step> <max_reads> <reps> <fq1> [--seed-cap C]\n"; return 2; }
    string cl_p = argv[2], fl_p = argv[3], pf2_p = argv[4];
    U klen = U(stoul(argv[5])); int step = stoi(argv[6]); size_t max_reads = stoull(argv[7]); int n_reps = stoi(argv[8]);
    V seed_cap = 0; vector<string> fqs;
    for (int i = 9; i < argc; ++i) {
        string a = argv[i];
        if (a == "--seed-cap" && i + 1 < argc) seed_cap = stoull(argv[++i]);
        else fqs.push_back(a);
    }

    auto reads = load_fastq_reads(fqs, max_reads);
    CladeIndexV2 clade; clade.load(cl_p, true);
    IndexV2 flat; flat.load(fl_p, true);
    bool have_pf = (pf2_p != "none"); void* pf = nullptr;
#ifndef NO_PF2
    if (have_pf) pf = dense_open(pf2_p.c_str());
#endif

    vector<pair<int32_t, V>> seed_codes, seed_codes_pf2;
    vector<TileHit> thits; vector<UnitigHit> uhits;
    FastRawBuf<WeightedVote> votes, scratch; HashVoteAgg hash_agg;
    thits.reserve(4096); uhits.reserve(4096);

    // Verify exact seed counts across all engines when seed_cap > 0; during timed voting, EVERY engine
    // pays its OWN 1-lookup per seed (including discarded high-frequency seeds!) and checks the cap LIVE in-loop (zero oracle!).
    if (seed_cap > 0) {
        V tot_s = 0, kept_s = 0, tot_h = 0, kept_h = 0;
        for (size_t ri = 0; ri < reads.size(); ++ri) {
            extract_read_codes_k(reads[ri], klen, step, seed_codes);
            extract_read_codes_pf2_k(reads[ri], klen, step, seed_codes_pf2);
            if (seed_codes.size() != seed_codes_pf2.size()) throw runtime_error("SEED_CAP count mismatch MSB vs PF2");
            for (size_t j = 0; j < seed_codes.size(); ++j) {
                V hc = clade.count_both(seed_codes[j].second);
                V hf = flat.count_both(seed_codes[j].second);
                if (hc != hf) throw runtime_error("SEED_CAP mismatch CLADE vs FLAT");
#ifndef NO_PF2
                if (have_pf && dense_count_u64_k(pf, seed_codes_pf2[j].second, klen) != hc) throw runtime_error("SEED_CAP mismatch PF2");
#endif
                ++tot_s; tot_h += hc;
                if (hc <= seed_cap) { ++kept_s; kept_h += hc; }
            }
        }
        cout << fixed << setprecision(4) << "SEED_CAP_STATS cap=" << seed_cap << " total_seeds=" << tot_s << " kept_seeds=" << kept_s
             << " kept_seed_pct=" << (tot_s ? 100.0 * kept_s / tot_s : 100.0) << " kept_hit_pct=" << (tot_h ? 100.0 * kept_h / tot_h : 100.0) << "\n";
    }

    auto run_read_votes = [&](const string& arm, size_t /*ri*/, const string& r, V& os, V& oc, V& odr, V& odf, double& tl, double& tp) {
        double ta = now_s();
        votes.clear();
        if (arm == "CLMT_clade") {
            extract_read_codes_k(r, klen, step, seed_codes);
            thits.clear();
            for (size_t j = 0; j < seed_codes.size(); ++j) {
                size_t prev = thits.size();
                clade.find_tiles_both(seed_codes[j].second, seed_codes[j].first, thits);
                if (seed_cap > 0) {
                    V tot = 0; for (size_t q = prev; q < thits.size(); ++q) tot += clade.tile_occ_cnt[thits[q].tile_id];
                    if (tot > seed_cap) { thits.resize(prev); continue; }
                }
                ++os;
            }
            sort(thits.begin(), thits.end());
            double tb = now_s(); tl += tb - ta;
            for (size_t i = 0; i < thits.size(); ) {
                size_t j = i + 1; while (j < thits.size() && thits[j] == thits[i]) ++j;
                U mult = U(j - i); ++oc;
                U tid = thits[i].tile_id;
                WeightedVote* dst = votes.reserve_append(clade.tile_occ_cnt[tid]);
                size_t k = 0;
                size_t deg = clade.emit_chain_votes(tid, thits[i].diag, thits[i].strand, mult,
                    [&](U h, int64_t d, U st, U w) { dst[k++] = {pack_vote_key(h, int32_t(d), st), w, 0}; });
                odr += V(mult) * deg; odf += deg; i = j;
            }
            tp += now_s() - tb;
        } else if (arm == "CLMT_flat") {
            extract_read_codes_k(r, klen, step, seed_codes);
            thits.clear();
            for (size_t j = 0; j < seed_codes.size(); ++j) {
                size_t prev = thits.size();
                flat.find_tiles_both(seed_codes[j].second, seed_codes[j].first, thits);
                if (seed_cap > 0) {
                    V tot = 0; for (size_t q = prev; q < thits.size(); ++q) { U tid = thits[q].tile_id; tot += flat.origins_begin[tid + 1] - flat.origins_begin[tid]; }
                    if (tot > seed_cap) { thits.resize(prev); continue; }
                }
                ++os;
            }
            sort(thits.begin(), thits.end());
            double tb = now_s(); tl += tb - ta;
            for (size_t i = 0; i < thits.size(); ) {
                size_t j = i + 1; while (j < thits.size() && thits[j] == thits[i]) ++j;
                U mult = U(j - i); ++oc;
                size_t deg = project_chain_raw_flat(flat, thits[i].tile_id, thits[i].diag, thits[i].strand, mult, votes);
                odr += V(mult) * deg; odf += deg; i = j;
            }
            tp += now_s() - tb;
        }
#ifndef NO_PF2
        else if (arm == "PF2_unitig_chain") {
            extract_read_codes_pf2_k(r, klen, step, seed_codes_pf2);
            uhits.clear();
            for (size_t j = 0; j < seed_codes_pf2.size(); ++j) {
                auto [p, fw_u64] = seed_codes_pf2[j];
                U ctg = 0, off = 0, occ = 0; uint8_t fw = 0;
                bool found = dense_unitig_query_u64_k(pf, fw_u64, klen, &ctg, &off, &fw, &occ);
                if (seed_cap > 0 && found && occ > seed_cap) continue; // live in-loop cap check, zero oracle!
                ++os;
                if (found) {
                    int32_t d = fw ? (int32_t(off) - p) : (int32_t(off) + p);
                    uhits.push_back({ctg, d, fw, off, p});
                }
            }
            sort(uhits.begin(), uhits.end());
            double tb = now_s(); tl += tb - ta;
            for (size_t i = 0; i < uhits.size(); ) {
                size_t j = i + 1; while (j < uhits.size() && uhits[j].same_chain(uhits[i])) ++j;
                U mult = U(j - i); ++oc;
                size_t deg = dense_project_votes_k(pf, uhits[i].ctg, uhits[i].rep_off, uhits[i].fw, uhits[i].rep_p, mult, klen, &votes, reserve_votes_pf);
                odr += V(mult) * deg; odf += deg; i = j;
            }
            tp += now_s() - tb;
        }
#endif
    };

    auto run_read_stream = [&](const string& arm, size_t /*ri*/, const string& r, V& os, V& oc, V& odr, V& odf, double& tl, double& tp) {
        double ta = now_s();
        hash_agg.reset();
        if (arm == "CLMT_clade") {
            extract_read_codes_k(r, klen, step, seed_codes);
            thits.clear();
            for (size_t j = 0; j < seed_codes.size(); ++j) {
                size_t prev = thits.size();
                clade.find_tiles_both(seed_codes[j].second, seed_codes[j].first, thits);
                if (seed_cap > 0) {
                    V tot = 0; for (size_t q = prev; q < thits.size(); ++q) tot += clade.tile_occ_cnt[thits[q].tile_id];
                    if (tot > seed_cap) { thits.resize(prev); continue; }
                }
                ++os;
            }
            sort(thits.begin(), thits.end());
            double tb = now_s(); tl += tb - ta;
            for (size_t i = 0; i < thits.size(); ) {
                size_t j = i + 1; while (j < thits.size() && thits[j] == thits[i]) ++j;
                U mult = U(j - i); ++oc;
                size_t deg = clade.emit_chain_votes(thits[i].tile_id, thits[i].diag, thits[i].strand, mult,
                    [&](U h, int64_t d, U st, U w) { hash_agg.add_one(pack_vote_key(h, int32_t(d), st), w); });
                odr += V(mult) * deg; odf += deg; i = j;
            }
            tp += now_s() - tb;
        } else if (arm == "CLMT_flat") {
            extract_read_codes_k(r, klen, step, seed_codes);
            thits.clear();
            for (size_t j = 0; j < seed_codes.size(); ++j) {
                size_t prev = thits.size();
                flat.find_tiles_both(seed_codes[j].second, seed_codes[j].first, thits);
                if (seed_cap > 0) {
                    V tot = 0; for (size_t q = prev; q < thits.size(); ++q) { U tid = thits[q].tile_id; tot += flat.origins_begin[tid + 1] - flat.origins_begin[tid]; }
                    if (tot > seed_cap) { thits.resize(prev); continue; }
                }
                ++os;
            }
            sort(thits.begin(), thits.end());
            double tb = now_s(); tl += tb - ta;
            for (size_t i = 0; i < thits.size(); ) {
                size_t j = i + 1; while (j < thits.size() && thits[j] == thits[i]) ++j;
                U mult = U(j - i); ++oc;
                size_t deg = project_chain_stream_flat(flat, thits[i].tile_id, thits[i].diag, thits[i].strand, mult, hash_agg);
                odr += V(mult) * deg; odf += deg; i = j;
            }
            tp += now_s() - tb;
        }
#ifndef NO_PF2
        else if (arm == "PF2_unitig_chain") {
            extract_read_codes_pf2_k(r, klen, step, seed_codes_pf2);
            uhits.clear();
            for (size_t j = 0; j < seed_codes_pf2.size(); ++j) {
                auto [p, fw_u64] = seed_codes_pf2[j];
                U ctg = 0, off = 0, occ = 0; uint8_t fw = 0;
                bool found = dense_unitig_query_u64_k(pf, fw_u64, klen, &ctg, &off, &fw, &occ);
                if (seed_cap > 0 && found && occ > seed_cap) continue;
                ++os;
                if (found) {
                    int32_t d = fw ? (int32_t(off) - p) : (int32_t(off) + p);
                    uhits.push_back({ctg, d, fw, off, p});
                }
            }
            sort(uhits.begin(), uhits.end());
            double tb = now_s(); tl += tb - ta;
            for (size_t i = 0; i < uhits.size(); ) {
                size_t j = i + 1; while (j < uhits.size() && uhits[j].same_chain(uhits[i])) ++j;
                U mult = U(j - i); ++oc;
                size_t deg = dense_project_votes_stream_k(pf, uhits[i].ctg, uhits[i].rep_off, uhits[i].fw, uhits[i].rep_p, mult, klen, &hash_agg, flush_votes_stream_pf);
                odr += V(mult) * deg; odf += deg; i = j;
            }
            tp += now_s() - tb;
        }
#endif
    };

    vector<string> arms = {"CLMT_clade", "CLMT_flat"};
    if (have_pf) arms.push_back("PF2_unitig_chain");

    // 100% per-read elementwise verification!
    vector<pair<V, U>> ref_v, cur_v; V vt = 0;
    for (size_t ri = 0; ri < reads.size(); ++ri) {
        V s=0, c=0, dr=0, df=0; double tl=0, tp=0;
        run_read_votes("CLMT_clade", ri, reads[ri], s, c, dr, df, tl, tp);
        collapse_to_vec(votes, scratch, ref_v); vt += ref_v.size();
        for (const auto& arm : arms) {
            if (arm != "CLMT_clade") {
                run_read_votes(arm, ri, reads[ri], s, c, dr, df, tl, tp);
                collapse_to_vec(votes, scratch, cur_v);
                if (cur_v != ref_v) throw runtime_error("ELEMENTWISE MISMATCH read=" + to_string(ri) + " arm=" + arm);
            }
            run_read_stream(arm, ri, reads[ri], s, c, dr, df, tl, tp);
            hash_agg.finish_to_vec(cur_v);
            if (cur_v != ref_v) throw runtime_error("STREAM ELEMENTWISE MISMATCH read=" + to_string(ri) + " arm=" + arm);
        }
    }
    cout << "ELEMENTWISE_VERIFY=PASS reads=" << reads.size() << " verified_tuples=" << vt << "\n";

    for (const auto& agg_name : vector<string>{"radix", "hash", "stream"}) {
        map<string, vector<double>> tot_t, l_t, p_t, a_t;
        map<string, tuple<V, V, V, V, V>> meta;
        for (int rep = 0; rep < n_reps; ++rep) {
            vector<string> order = arms;
            rotate(order.begin(), order.begin() + (rep % order.size()), order.end());
            for (const auto& arm : order) {
                V s=0, c=0, dr=0, df=0, dig=14695981039346656037ULL; double tl=0, tp=0, ta=0;
                double t0 = now_s();
                for (size_t ri = 0; ri < reads.size(); ++ri) {
                    V rh = 0;
                    if (agg_name == "stream") {
                        run_read_stream(arm, ri, reads[ri], s, c, dr, df, tl, tp);
                        double t1 = now_s(); rh = hash_agg.finish_commutative_hash(); ta += now_s() - t1;
                    } else {
                        run_read_votes(arm, ri, reads[ri], s, c, dr, df, tl, tp);
                        double t1 = now_s();
                        rh = (agg_name == "hash") ? hash_agg.collapse_and_hash_commutative(votes) : collapse_and_hash_radix(votes, scratch);
                        ta += now_s() - t1;
                    }
                    dig = (dig ^ rh) * 1099511628211ULL;
                }
                tot_t[arm].push_back(now_s() - t0); l_t[arm].push_back(tl); p_t[arm].push_back(tp); a_t[arm].push_back(ta);
                meta[arm] = {s, c, dr, df, dig};
            }
        }
        V ref_dig = get<4>(meta[arms[0]]);
        for (const auto& arm : arms) {
            auto [s, c, dr, df, dig] = meta[arm];
            if (dig != ref_dig) throw runtime_error("DIGEST MISMATCH agg=" + agg_name + " arm=" + arm);
            auto tv = tot_t[arm];
            sort(tv.begin(), tv.end());
            cout << fixed << setprecision(6)
                 << "VOTE_SUMMARY agg=" << agg_name << " arm=" << arm
                 << " median_s=" << median_val(tot_t[arm]) << " min_s=" << tv.front() << " max_s=" << tv.back()
                 << " lookup_s=" << median_val(l_t[arm])
                 << " project_s=" << median_val(p_t[arm]) << " agg_s=" << median_val(a_t[arm])
                 << " seeds=" << s << " chains=" << c << " direct=" << dr << " deferred=" << df
                 << " rho=" << setprecision(4) << (df ? double(dr) / df : 1.0) << " digest=" << hex << dig << dec << "\n";
        }
    }
#ifndef NO_PF2
    if (pf) dense_close(pf);
#endif
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) { cerr << "usage: bench_clade <build|rss|locate|voting> ...\n"; return 2; }
    string sub = argv[1];
    if (sub == "build") return cmd_build(argc, argv);
    if (sub == "rss") return cmd_rss(argc, argv);
    if (sub == "locate") return cmd_locate(argc, argv);
    if (sub == "voting") return cmd_voting(argc, argv);
    throw runtime_error("unknown subcommand: " + sub);
}
