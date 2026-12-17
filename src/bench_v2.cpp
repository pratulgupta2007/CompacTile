// TessLocate V2 Unified Benchmark Driver (U1: Canonical 1-Lookup + Branchless Split-Origin; U2: Live 64-bit k=31)
// Supports build, locate (sorted/unsorted/count/absent), and exact deferred diagonal voting (radix/hash/stream + --seed-cap)
// for any odd k in [11, 31], comparing CLMT_v2, CDC_v2, and Pufferfish2 dense with exact elementwise verification.
#include "index_v2.hpp"
#include <filesystem>
#include <iomanip>
#include <map>
#include <numeric>
#include <tuple>

using namespace tessv2;

struct WeightedVote {
    V key;   // (ref_id << 33) | (uint32_t(diag + 0x40000000) << 1) | (strand & 1)
    U count;
    U _pad;
    bool operator<(const WeightedVote& o) const { return key < o.key; }
};
static_assert(sizeof(WeightedVote) == 16, "WeightedVote ABI must match Rust #[repr(C)]");

#ifndef NO_PF2
extern "C" {
void dense_close(void*);
void* dense_open(const char*);
size_t dense_count_k(const void*, const char*, size_t);
void dense_buffer_k(const void*, const char*, size_t, void*, Hit* (*)(void*, size_t));
uint8_t dense_unitig_query_k(const void*, const char*, size_t, uint32_t*, uint32_t*, uint8_t*);
size_t dense_project_votes_k(
    const void*, uint32_t, uint32_t, uint8_t, int32_t, uint32_t, size_t,
    void*, WeightedVote* (*)(void*, size_t));
size_t dense_project_votes_stream_k(
    const void*, uint32_t, uint32_t, uint8_t, int32_t, uint32_t, size_t,
    void*, void (*)(void*, const WeightedVote*, size_t));
}
#endif

template <typename T>
struct RawBuf {
    T* data = nullptr;
    size_t len = 0;
    size_t cap = 0;
    ~RawBuf() { free(data); }
    void clear() { len = 0; }
    T* alloc_uninit(size_t n) {
        if (n > cap) {
            size_t nc = max(n, cap ? cap * 2 : size_t(4096));
            auto* p = static_cast<T*>(realloc(data, nc * sizeof(T)));
            if (!p) throw bad_alloc();
            data = p;
            cap = nc;
        }
        len = n;
        return data;
    }
    T* reserve_append(size_t add) {
        size_t need = len + add;
        if (need > cap) {
            size_t nc = max(need, cap ? cap * 2 : size_t(65536));
            auto* p = static_cast<T*>(realloc(data, nc * sizeof(T)));
            if (!p) throw bad_alloc();
            data = p;
            cap = nc;
        }
        T* dst = data + len;
        len = need;
        return dst;
    }
};

static Hit* alloc_hits_pf(void* ctx, size_t n) {
    return static_cast<RawBuf<Hit>*>(ctx)->alloc_uninit(n);
}
static WeightedVote* reserve_votes_pf(void* ctx, size_t add) {
    return static_cast<RawBuf<WeightedVote>*>(ctx)->reserve_append(add);
}

static inline V pack_vote_key(U ref_id, int32_t diag, U strand) {
    return (V(ref_id) << 33) | (V(U(diag + 0x40000000)) << 1) | V(strand & 1u);
}

static vector<string> read_lines(const string& path, bool fasta = false) {
    ifstream in(path);
    if (!in) throw runtime_error("cannot open: " + path);
    vector<string> out;
    string l, cur;
    bool in_rec = false;
    while (getline(in, l)) {
        if (!l.empty() && l.back() == '\r') l.pop_back();
        if (l.empty()) continue;
        if (fasta) {
            if (l[0] == '>') {
                if (in_rec) { out.push_back(move(cur)); cur.clear(); }
                in_rec = true;
            } else {
                for (char& c : l) if (c >= 'a' && c <= 'z') c = char(c - 'a' + 'A');
                cur += l;
            }
        } else {
            out.push_back(move(l));
        }
    }
    if (fasta && in_rec) out.push_back(move(cur));
    return out;
}

static vector<string> load_fastq_reads(const vector<string>& paths, size_t max_reads) {
    vector<string> reads;
    for (const auto& p : paths) {
        ifstream f(p);
        if (!f) throw runtime_error("cannot open fastq: " + p);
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

static void order_hits_span(Hit* data, size_t len, RawBuf<Hit>& scratch) {
    if (len < 512) {
        sort(data, data + len);
        return;
    }
    Hit* cur = data;
    Hit* tmp = scratch.alloc_uninit(len);
    for (int field : {2, 1, 0}) {
        U varying = 0, first = cur[0][field];
        for (size_t i = 0; i < len; ++i) varying |= cur[i][field] ^ first;
        for (unsigned shift = 0; shift < 32; shift += 10) {
            if (!((varying >> shift) & 1023)) continue;
            array<size_t, 1024> offset{};
            for (size_t i = 0; i < len; ++i) ++offset[(cur[i][field] >> shift) & 1023];
            size_t total = 0;
            for (size_t& count : offset) {
                size_t next = total + count;
                count = total;
                total = next;
            }
            for (size_t i = 0; i < len; ++i) tmp[offset[(cur[i][field] >> shift) & 1023]++] = cur[i];
            swap(cur, tmp);
        }
    }
    if (cur != data) memcpy(data, cur, len * sizeof(Hit));
}

static WeightedVote* radix_sort_votes(RawBuf<WeightedVote>& v, RawBuf<WeightedVote>& scratch) {
    size_t n = v.len;
    WeightedVote* cur = v.data;
    if (n < 256) {
        sort(cur, cur + n);
        return cur;
    }
    WeightedVote* tmp = scratch.alloc_uninit(n);
    V varying = 0, first = cur[0].key;
    for (size_t i = 0; i < n; ++i) varying |= (cur[i].key ^ first);
    for (unsigned shift = 0; shift < 64; shift += 11) {
        if (!((varying >> shift) & 2047ULL)) continue;
        array<size_t, 2048> offset{};
        for (size_t i = 0; i < n; ++i) ++offset[(cur[i].key >> shift) & 2047ULL];
        size_t total = 0;
        for (size_t& c : offset) {
            size_t next = total + c;
            c = total;
            total = next;
        }
        for (size_t i = 0; i < n; ++i) tmp[offset[(cur[i].key >> shift) & 2047ULL]++] = cur[i];
        swap(cur, tmp);
    }
    return cur;
}

struct HashVoteAgg {
    struct Slot { V key; U count; U gen; };
    vector<Slot> tab;
    vector<U> touched;
    RawBuf<WeightedVote> distinct;
    U cur_gen = 1;
    unsigned shift = 48;
    HashVoteAgg() : tab(1u << 16, {0, 0, 0}) { touched.reserve(65536); }
    void rehash(size_t new_cap) {
        vector<Slot> nt(new_cap, {0, 0, 0});
        unsigned nshift = 64;
        for (size_t c = new_cap; c > 1; c >>= 1) --nshift;
        size_t mask = new_cap - 1;
        vector<U> ntouched;
        ntouched.reserve(touched.size() * 2);
        for (U old_idx : touched) {
            Slot s = tab[old_idx];
            size_t i = size_t((s.key * 11400714819323198485ULL) >> nshift);
            while (nt[i].gen == cur_gen) i = (i + 1) & mask;
            nt[i] = s;
            ntouched.push_back(U(i));
        }
        tab.swap(nt);
        touched.swap(ntouched);
        shift = nshift;
    }
    static inline V smix64(V x) {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
    void reset() {
        if (++cur_gen == 0) {
            for (auto& s : tab) s.gen = 0;
            cur_gen = 1;
        }
        touched.clear();
    }
    void add_chunk(const WeightedVote* src, size_t n) {
        size_t cap = tab.size(), mask = cap - 1, limit = cap >> 1;
        for (size_t idx = 0; idx < n; ++idx) {
            V k = src[idx].key;
            U w = src[idx].count;
            size_t i = size_t((k * 11400714819323198485ULL) >> shift);
            while (true) {
                Slot& s = tab[i];
                if (s.gen != cur_gen) {
                    s = {k, w, cur_gen};
                    touched.push_back(U(i));
                    if (touched.size() > limit) {
                        rehash(cap << 1);
                        cap = tab.size(); mask = cap - 1; limit = cap >> 1;
                    }
                    break;
                }
                if (s.key == k) { s.count += w; break; }
                i = (i + 1) & mask;
            }
        }
    }
    V finish_commutative_hash() const {
        size_t nd = touched.size();
        if (nd == 0) return 14695981039346656037ULL;
        V hsum = 0, hxor = 0;
        for (size_t j = 0; j < nd; ++j) {
            const Slot& s = tab[touched[j]];
            V z = smix64(s.key ^ (V(s.count) * 0x9e3779b97f4a7c15ULL));
            hsum += z;
            hxor ^= z;
        }
        return smix64(hsum + V(nd)) ^ smix64(hxor ^ (V(nd) << 1));
    }
    void finish_to_vec(vector<pair<V, U>>& out) const {
        out.clear();
        out.reserve(touched.size());
        for (U idx : touched) out.push_back({tab[idx].key, tab[idx].count});
        sort(out.begin(), out.end());
    }
    V collapse_and_hash_commutative(const RawBuf<WeightedVote>& v) {
        reset();
        if (v.len) add_chunk(v.data, v.len);
        return finish_commutative_hash();
    }
};

static void flush_votes_stream_pf(void* ctx, const WeightedVote* ptr, size_t n) {
    static_cast<HashVoteAgg*>(ctx)->add_chunk(ptr, n);
}

static V collapse_and_hash_radix(RawBuf<WeightedVote>& v, RawBuf<WeightedVote>& scratch) {
    size_t n = v.len;
    if (n == 0) return 14695981039346656037ULL;
    WeightedVote* cur = radix_sort_votes(v, scratch);
    V hsum = 0, hxor = 0;
    size_t nd = 0, i = 0;
    while (i < n) {
        V k = cur[i].key;
        U cnt = cur[i].count;
        size_t j = i + 1;
        while (j < n && cur[j].key == k) { cnt += cur[j].count; ++j; }
        V z = HashVoteAgg::smix64(k ^ (V(cnt) * 0x9e3779b97f4a7c15ULL));
        hsum += z;
        hxor ^= z;
        ++nd;
        i = j;
    }
    return HashVoteAgg::smix64(hsum + V(nd)) ^ HashVoteAgg::smix64(hxor ^ (V(nd) << 1));
}

static void collapse_to_vec(RawBuf<WeightedVote>& v, RawBuf<WeightedVote>& scratch, vector<pair<V, U>>& out) {
    out.clear();
    size_t n = v.len;
    if (n == 0) return;
    WeightedVote* cur = radix_sort_votes(v, scratch);
    size_t i = 0;
    while (i < n) {
        V k = cur[i].key;
        U cnt = cur[i].count;
        size_t j = i + 1;
        while (j < n && cur[j].key == k) { cnt += cur[j].count; ++j; }
        out.push_back({k, cnt});
        i = j;
    }
}

// Branchless split-origin deferred projection for IndexV2
static inline size_t project_chain_raw_v2(const IndexV2& idx, U id, int32_t tile_diag, U strand, U weight, RawBuf<WeightedVote>& out) {
    U b0 = idx.origins_begin[id], sp = idx.origins_rc_split[id], b1 = idx.origins_begin[id + 1];
    size_t n = size_t(b1 - b0);
    WeightedVote* dst = out.reserve_append(n);
    size_t k = 0;
    if (idx.decoded_mode) {
        for (U j = b0; j < sp; ++j) {
            auto o = idx.origins[j];
            dst[k++] = {pack_vote_key(o[0], int32_t(o[1]) + tile_diag, strand), weight, 0};
        }
        if (sp < b1) {
            int32_t rc_off = int32_t(idx.valid_starts[id]) - 1 - tile_diag;
            U rstrand = strand ^ 1u;
            for (U j = sp; j < b1; ++j) {
                auto o = idx.origins[j];
                dst[k++] = {pack_vote_key(o[0], int32_t(o[1]) + rc_off, rstrand), weight, 0};
            }
        }
    } else {
        for (U j = b0; j < sp; ++j) {
            dst[k++] = {pack_vote_key(U(idx.run_ids.at(j)), int32_t(idx.positions.at(j)) + tile_diag, strand), weight, 0};
        }
        if (sp < b1) {
            int32_t rc_off = int32_t(idx.valid_starts[id]) - 1 - tile_diag;
            U rstrand = strand ^ 1u;
            for (U j = sp; j < b1; ++j) {
                dst[k++] = {pack_vote_key(U(idx.run_ids.at(j)), int32_t(idx.positions.at(j)) + rc_off, rstrand), weight, 0};
            }
        }
    }
    return n;
}

static inline size_t project_chain_stream_v2(const IndexV2& idx, U id, int32_t tile_diag, U strand, U weight, HashVoteAgg& agg) {
    U b0 = idx.origins_begin[id], sp = idx.origins_rc_split[id], b1 = idx.origins_begin[id + 1];
    size_t n = size_t(b1 - b0);
    WeightedVote buf[512];
    size_t m = 0;
    if (idx.decoded_mode) {
        for (U j = b0; j < sp; ++j) {
            auto o = idx.origins[j];
            buf[m++] = {pack_vote_key(o[0], int32_t(o[1]) + tile_diag, strand), weight, 0};
            if (m == 512) { agg.add_chunk(buf, 512); m = 0; }
        }
        if (sp < b1) {
            int32_t rc_off = int32_t(idx.valid_starts[id]) - 1 - tile_diag;
            U rstrand = strand ^ 1u;
            for (U j = sp; j < b1; ++j) {
                auto o = idx.origins[j];
                buf[m++] = {pack_vote_key(o[0], int32_t(o[1]) + rc_off, rstrand), weight, 0};
                if (m == 512) { agg.add_chunk(buf, 512); m = 0; }
            }
        }
    } else {
        for (U j = b0; j < sp; ++j) {
            buf[m++] = {pack_vote_key(U(idx.run_ids.at(j)), int32_t(idx.positions.at(j)) + tile_diag, strand), weight, 0};
            if (m == 512) { agg.add_chunk(buf, 512); m = 0; }
        }
        if (sp < b1) {
            int32_t rc_off = int32_t(idx.valid_starts[id]) - 1 - tile_diag;
            U rstrand = strand ^ 1u;
            for (U j = sp; j < b1; ++j) {
                buf[m++] = {pack_vote_key(U(idx.run_ids.at(j)), int32_t(idx.positions.at(j)) + rc_off, rstrand), weight, 0};
                if (m == 512) { agg.add_chunk(buf, 512); m = 0; }
            }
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

static void extract_read_seeds_k(const string& r, U klen, int step, vector<pair<int32_t, V>>& out_codes, vector<pair<int32_t, const char*>>& out_ptrs) {
    out_codes.clear();
    out_ptrs.clear();
    if (r.size() < klen) return;
    const V mask = (klen == 32) ? ~V(0) : ((V(1) << (2 * klen)) - 1ULL);
    if (step > 0) {
        V word = 0;
        U valid_run = 0;
        for (size_t i = 0; i < r.size(); ++i) {
            char c = r[i];
            if (c == 'A' || c == 'C' || c == 'G' || c == 'T') {
                word = ((word << 2) | base4(c)) & mask;
                ++valid_run;
            } else {
                valid_run = 0;
            }
            if (valid_run >= klen) {
                int32_t p = int32_t(i) - int32_t(klen) + 1;
                if (p % step == 0) {
                    out_codes.push_back({p, word});
                    out_ptrs.push_back({p, r.data() + p});
                }
            }
        }
        return;
    }
    int w = -step;
    vector<pair<int32_t, V>> valid;
    vector<V> hashes;
    V word = 0;
    U valid_run = 0;
    auto flush_run = [&]() {
        if (valid.empty()) return;
        int n = int(valid.size());
        if (n <= w) {
            int best = 0;
            for (int j = 1; j < n; ++j) if (hashes[j] < hashes[best]) best = j;
            out_codes.push_back(valid[best]);
            out_ptrs.push_back({valid[best].first, r.data() + valid[best].first});
        } else {
            int last_emitted = -1;
            for (int s = 0; s <= n - w; ++s) {
                int best = s;
                for (int j = s + 1; j < s + w; ++j)
                    if (hashes[j] < hashes[best]) best = j;
                if (best != last_emitted) {
                    out_codes.push_back(valid[best]);
                    out_ptrs.push_back({valid[best].first, r.data() + valid[best].first});
                    last_emitted = best;
                }
            }
        }
        valid.clear();
        hashes.clear();
    };
    for (size_t i = 0; i < r.size(); ++i) {
        char c = r[i];
        if (c == 'A' || c == 'C' || c == 'G' || c == 'T') {
            word = ((word << 2) | base4(c)) & mask;
            ++valid_run;
            if (valid_run >= klen) {
                int32_t p = int32_t(i) - int32_t(klen) + 1;
                V canon = min(word, rev64(word, klen));
                valid.push_back({p, word});
                hashes.push_back(mix64(canon));
            }
        } else {
            flush_run();
            valid_run = 0;
        }
    }
    flush_run();
}

static double median_val(vector<double> v) {
    sort(v.begin(), v.end());
    size_t n = v.size();
    return (n % 2) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

static int cmd_build(int argc, char** argv) {
    if (argc < 7) {
        cerr << "usage: bench_v2 build <clmt|cdc|reg> <out.idx> <ref.fa> <k> <w> [param] [max_tile]\n";
        return 2;
    }
    string mode = argv[2], out_p = argv[3], ref_p = argv[4];
    U klen = U(stoul(argv[5])), win = U(stoul(argv[6]));
    U param = (argc >= 8) ? U(stoul(argv[7])) : (mode == "clmt" ? 23u : (mode == "cdc" ? 32u : 47u));
    U max_tile = (argc >= 9) ? U(stoul(argv[8])) : 256u;

    auto seqs = read_lines(ref_p, true);
    IndexV2 idx;
    idx.seed_length = klen;
    idx.window = win;
    idx.maximum = max_tile;
    if (mode == "clmt") { idx.rule = 3; idx.clmt_r = param; idx.clmt_s = 16; }
    else if (mode == "cdc") { idx.rule = 0; idx.minimum = param; idx.modulus = 16; }
    else if (mode == "reg") { idx.rule = 1; idx.stride = param; }
    else throw runtime_error("unknown build mode: " + mode);

    double t0 = now_s();
    idx.build(seqs);
    size_t bytes = idx.save(out_p);
    double build_s = now_s() - t0;

    V tot_origins = idx.origins_begin.empty() ? 0 : idx.origins_begin.back();
    V tot_bp = 0;
    for (const auto& s : seqs) tot_bp += s.size();
    double mean_bp = tot_origins ? double(tot_bp) / double(tot_origins) : 0.0;
    cout << fixed << setprecision(6)
         << "BUILD mode=" << mode << " k=" << klen << " w=" << win << " param=" << param
         << " build_s=" << build_s << " bytes=" << bytes
         << " tiles=" << idx.valid_starts.size() << " origins=" << tot_origins
         << " heavy=" << idx.heavy.size() << " mean_bp=" << setprecision(2) << mean_bp << "\n";
    return 0;
}

static int cmd_locate(int argc, char** argv) {
    if (argc < 8) {
        cerr << "usage: bench_v2 locate <clmt.idx> <cdc.idx> <pf2_dir_or_none> <k> <reps> <queries.txt> [absent.txt_or_none] [--packed]\n";
        return 2;
    }
    string clmt_p = argv[2], cdc_p = argv[3], pf2_p = argv[4];
    U klen = U(stoul(argv[5]));
    int reps = stoi(argv[6]);
    string q_p = argv[7];
    string abs_p = (argc >= 9 && string(argv[8]) != "--packed") ? argv[8] : "none";
    bool packed = false;
    for (int i = 8; i < argc; ++i) if (string(argv[i]) == "--packed") packed = true;

    auto queries = read_lines(q_p, false);
    for (const auto& q : queries) {
        if (q.size() != klen) throw runtime_error("query length mismatch: expected " + to_string(klen));
    }
    vector<string> abs_qs;
    if (abs_p != "none") {
        abs_qs = read_lines(abs_p, false);
        for (const auto& q : abs_qs) {
            if (q.size() != klen) throw runtime_error("absent query length mismatch");
        }
    }

    double t0 = now_s();
    IndexV2 clmt; clmt.load(clmt_p, !packed);
    double clmt_load_s = now_s() - t0;

    t0 = now_s();
    IndexV2 cdc; cdc.load(cdc_p, !packed);
    double cdc_load_s = now_s() - t0;

    bool have_pf = (pf2_p != "none");
    void* pf = nullptr;
    double pf_load_s = 0.0;
#ifndef NO_PF2
    if (have_pf) {
        t0 = now_s();
        pf = dense_open(pf2_p.c_str());
        pf_load_s = now_s() - t0;
    }
#else
    if (have_pf) throw runtime_error("compiled with -DNO_PF2");
#endif

    // Exact untimed verification across all arms on all queries
    vector<Hit> h_clmt, h_cdc;
    RawBuf<Hit> pf_buf, scratch;
    V total_hits = 0;
    for (size_t i = 0; i < queries.size(); ++i) {
        V qc = code64(queries[i]);
        h_clmt.clear(); clmt.find_both(qc, h_clmt);
        h_cdc.clear(); cdc.find_both(qc, h_cdc);
        sort(h_clmt.begin(), h_clmt.end());
        sort(h_cdc.begin(), h_cdc.end());
        if (h_clmt != h_cdc)
            throw runtime_error("LOCATE verify mismatch CLMT vs CDC on query " + to_string(i));
        if (clmt.count_both(qc) != h_clmt.size() || cdc.count_both(qc) != h_cdc.size())
            throw runtime_error("COUNT verify mismatch on query " + to_string(i));
#ifndef NO_PF2
        if (have_pf) {
            pf_buf.len = 0;
            dense_buffer_k(pf, queries[i].data(), klen, &pf_buf, alloc_hits_pf);
            sort(pf_buf.data, pf_buf.data + pf_buf.len);
            if (pf_buf.len != h_clmt.size() || memcmp(pf_buf.data, h_clmt.data(), pf_buf.len * sizeof(Hit)) != 0)
                throw runtime_error("LOCATE verify mismatch CLMT vs PF2 on query " + to_string(i));
            if (dense_count_k(pf, queries[i].data(), klen) != h_clmt.size())
                throw runtime_error("COUNT verify mismatch PF2 on query " + to_string(i));
        }
#endif
        total_hits += h_clmt.size();
    }
    // Filter & verify absent queries so 100% are genuinely absent across all engines!
    size_t abs_replaced = 0;
    if (!abs_qs.empty()) {
        V rng_state = 0x9e3779b97f4a7c15ULL ^ (V(klen) << 32);
        auto next_rand_kmer = [&]() -> string {
            string s(klen, 'A');
            for (U b = 0; b < klen; ++b) {
                rng_state = rng_state * 6364136223846793005ULL + 1442695040888963407ULL;
                s[b] = "ACGT"[(rng_state >> 62) & 3ULL];
            }
            return s;
        };
        for (size_t i = 0; i < abs_qs.size(); ++i) {
            while (true) {
                V ac = code64(abs_qs[i]);
                V c1 = clmt.count_both(ac), c2 = cdc.count_both(ac);
                if (c1 != c2) throw runtime_error("ABSENT verify mismatch CLMT vs CDC");
#ifndef NO_PF2
                if (have_pf && dense_count_k(pf, abs_qs[i].data(), klen) != c1)
                    throw runtime_error("ABSENT verify mismatch CLMT vs PF2");
#endif
                if (c1 == 0) break;
                abs_qs[i] = next_rand_kmer();
                ++abs_replaced;
            }
        }
    }
    cout << "LOCATE_VERIFY=PASS queries=" << queries.size() << " total_hits=" << total_hits
         << " abs_verified=" << abs_qs.size() << " abs_replaced=" << abs_replaced
         << fixed << setprecision(6)
         << " load_clmt=" << clmt_load_s << " load_cdc=" << cdc_load_s << " load_pf2=" << pf_load_s << "\n";

    vector<string> arms = {"CLMT_v2", "CDC_v2"};
    if (have_pf) arms.push_back("PF2_dense");

    auto run_task = [&](const string& task) {
        map<string, vector<double>> times;
        for (int r = 0; r < reps; ++r) {
            vector<string> order = arms;
            rotate(order.begin(), order.begin() + (r % order.size()), order.end());
            if (r & 1) reverse(order.begin(), order.end());
            for (const auto& arm : order) {
                double ts = now_s();
                volatile V sink = 0;
                if (task == "locate_sorted" || task == "locate_unsorted") {
                    bool do_sort = (task == "locate_sorted");
                    for (size_t i = 0; i < queries.size(); ++i) {
                        if (arm == "CLMT_v2") {
                            h_clmt.clear(); clmt.find_both(code64(queries[i]), h_clmt);
                            if (do_sort) order_hits_span(h_clmt.data(), h_clmt.size(), scratch);
                            sink += h_clmt.size();
                        } else if (arm == "CDC_v2") {
                            h_cdc.clear(); cdc.find_both(code64(queries[i]), h_cdc);
                            if (do_sort) order_hits_span(h_cdc.data(), h_cdc.size(), scratch);
                            sink += h_cdc.size();
                        }
#ifndef NO_PF2
                        else if (arm == "PF2_dense") {
                            pf_buf.len = 0;
                            dense_buffer_k(pf, queries[i].data(), klen, &pf_buf, alloc_hits_pf);
                            if (do_sort) order_hits_span(pf_buf.data, pf_buf.len, scratch);
                            sink += pf_buf.len;
                        }
#endif
                    }
                } else if (task == "count") {
                    for (size_t i = 0; i < queries.size(); ++i) {
                        if (arm == "CLMT_v2") sink += clmt.count_both(code64(queries[i]));
                        else if (arm == "CDC_v2") sink += cdc.count_both(code64(queries[i]));
#ifndef NO_PF2
                        else if (arm == "PF2_dense") sink += dense_count_k(pf, queries[i].data(), klen);
#endif
                    }
                } else if (task == "absent") {
                    for (size_t i = 0; i < abs_qs.size(); ++i) {
                        if (arm == "CLMT_v2") sink += clmt.count_both(code64(abs_qs[i]));
                        else if (arm == "CDC_v2") sink += cdc.count_both(code64(abs_qs[i]));
#ifndef NO_PF2
                        else if (arm == "PF2_dense") sink += dense_count_k(pf, abs_qs[i].data(), klen);
#endif
                    }
                    if (sink != 0) throw runtime_error("ABSENT timed loop observed non-zero hits!");
                }
                double dt = now_s() - ts;
                times[arm].push_back(dt);
                (void)sink;
            }
        }
        for (const auto& arm : arms) {
            double med = median_val(times[arm]);
            double ns_per_q = (task == "absent")
                ? (med * 1e9 / double(max<size_t>(1, abs_qs.size())))
                : (med * 1e9 / double(max<size_t>(1, queries.size())));
            cout << fixed << setprecision(6)
                 << "LOCATE_SUMMARY task=" << task << " arm=" << arm
                 << " median_s=" << med << " ns_per_q=" << setprecision(2) << ns_per_q << "\n";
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
    if (argc < 10) {
        cerr << "usage: bench_v2 voting <clmt.idx> <cdc.idx> <pf2_dir_or_none> <k> <step_or_neg_minw> <max_reads> <reps> <fq1> [fq2 ...] [--seed-cap C] [--all-agg] [--packed]\n";
        return 2;
    }
    string clmt_p = argv[2], cdc_p = argv[3], pf2_p = argv[4];
    U klen = U(stoul(argv[5]));
    int step = stoi(argv[6]);
    size_t max_reads = stoull(argv[7]);
    int n_reps = stoi(argv[8]);
    V seed_cap = 0;
    bool all_agg = true, packed = false;
    vector<string> fqs;
    for (int i = 9; i < argc; ++i) {
        string a = argv[i];
        if (a == "--seed-cap" && i + 1 < argc) seed_cap = stoull(argv[++i]);
        else if (a == "--all-agg") all_agg = true;
        else if (a == "--packed") packed = true;
        else fqs.push_back(a);
    }

    auto reads = load_fastq_reads(fqs, max_reads);
    IndexV2 clmt, cdc;
    clmt.load(clmt_p, !packed);
    cdc.load(cdc_p, !packed);
    bool have_pf = (pf2_p != "none");
    void* pf = nullptr;
#ifndef NO_PF2
    if (have_pf) pf = dense_open(pf2_p.c_str());
#else
    if (have_pf) throw runtime_error("compiled with -DNO_PF2");
#endif

    vector<pair<int32_t, V>> seed_codes;
    vector<pair<int32_t, const char*>> seed_ptrs;
    vector<TileHit> thits;
    vector<UnitigHit> uhits;
    RawBuf<WeightedVote> votes, scratch;
    HashVoteAgg hash_agg;
    thits.reserve(4096); uhits.reserve(4096);

    // Precompute shared exact seed mask if --seed-cap > 0
    vector<vector<uint8_t>> seed_keep;
    if (seed_cap > 0) {
        seed_keep.resize(reads.size());
        vector<V> all_hits;
        V total_seeds = 0, kept_seeds = 0, total_hits = 0, kept_hits = 0;
        for (size_t ri = 0; ri < reads.size(); ++ri) {
            extract_read_seeds_k(reads[ri], klen, step, seed_codes, seed_ptrs);
            auto& mk = seed_keep[ri];
            mk.resize(seed_codes.size());
            for (size_t j = 0; j < seed_codes.size(); ++j) {
                V hc = clmt.count_both(seed_codes[j].second);
                V hd = cdc.count_both(seed_codes[j].second);
                if (hc != hd) throw runtime_error("SEED_CAP mismatch CLMT vs CDC");
#ifndef NO_PF2
                if (have_pf) {
                    V hp = dense_count_k(pf, seed_ptrs[j].second, klen);
                    if (hc != hp) throw runtime_error("SEED_CAP mismatch CLMT vs PF2: " + to_string(hc) + " vs " + to_string(hp));
                }
#endif
                all_hits.push_back(hc);
                ++total_seeds; total_hits += hc;
                if (hc <= seed_cap) { mk[j] = 1; ++kept_seeds; kept_hits += hc; }
                else mk[j] = 0;
            }
        }
        sort(all_hits.begin(), all_hits.end());
        auto qtile = [&](double p) -> V {
            if (all_hits.empty()) return 0;
            return all_hits[min(all_hits.size() - 1, size_t(p * double(all_hits.size() - 1)))];
        };
        cout << fixed << setprecision(4)
             << "SEED_CAP_STATS cap=" << seed_cap
             << " total_seeds=" << total_seeds << " kept_seeds=" << kept_seeds
             << " kept_seed_pct=" << (total_seeds ? 100.0 * double(kept_seeds) / double(total_seeds) : 100.0)
             << " total_hits=" << total_hits << " kept_hits=" << kept_hits
             << " kept_hit_pct=" << (total_hits ? 100.0 * double(kept_hits) / double(total_hits) : 100.0)
             << " q_med=" << qtile(0.50) << " q_p95=" << qtile(0.95)
             << " q_p99=" << qtile(0.99) << " q_max=" << qtile(1.0) << "\n";
    }

    auto apply_mask = [&](size_t ri) {
        if (seed_cap == 0) return;
        const auto& mk = seed_keep[ri];
        size_t dst = 0;
        for (size_t j = 0; j < seed_codes.size(); ++j) {
            if (mk[j]) { seed_codes[dst] = seed_codes[j]; seed_ptrs[dst] = seed_ptrs[j]; ++dst; }
        }
        seed_codes.resize(dst);
        seed_ptrs.resize(dst);
    };

    auto run_read_votes = [&](const string& arm, size_t ri, const string& r,
                              V& out_seeds, V& out_chains, V& out_dir, V& out_def,
                              double& tl, double& tp) {
        double ta = now_s();
        extract_read_seeds_k(r, klen, step, seed_codes, seed_ptrs);
        apply_mask(ri);
        out_seeds += seed_codes.size();
        votes.clear();
        if (arm == "CLMT_v2" || arm == "CDC_v2") {
            const IndexV2& idx = (arm == "CLMT_v2") ? clmt : cdc;
            thits.clear();
            for (auto [p, key] : seed_codes) idx.find_tiles_both(key, p, thits);
            sort(thits.begin(), thits.end());
            double tb = now_s(); tl += tb - ta;
            size_t i = 0;
            while (i < thits.size()) {
                size_t j = i + 1;
                while (j < thits.size() && thits[j] == thits[i]) ++j;
                U mult = U(j - i);
                ++out_chains;
                size_t deg = project_chain_raw_v2(idx, thits[i].tile_id, thits[i].diag, thits[i].strand, mult, votes);
                out_dir += V(mult) * deg;
                out_def += deg;
                i = j;
            }
            tp += now_s() - tb;
        }
#ifndef NO_PF2
        else if (arm == "PF2_unitig_chain") {
            uhits.clear();
            for (auto [p, ptr] : seed_ptrs) {
                U ctg = 0, off = 0; uint8_t fw = 0;
                if (dense_unitig_query_k(pf, ptr, klen, &ctg, &off, &fw)) {
                    int32_t d = fw ? (int32_t(off) - p) : (int32_t(off) + p);
                    uhits.push_back({ctg, d, fw, off, p});
                }
            }
            sort(uhits.begin(), uhits.end());
            double tb = now_s(); tl += tb - ta;
            size_t i = 0;
            while (i < uhits.size()) {
                size_t j = i + 1;
                while (j < uhits.size() && uhits[j].same_chain(uhits[i])) ++j;
                U mult = U(j - i);
                ++out_chains;
                size_t deg = dense_project_votes_k(pf, uhits[i].ctg, uhits[i].rep_off, uhits[i].fw,
                                                   uhits[i].rep_p, mult, klen, &votes, reserve_votes_pf);
                out_dir += V(mult) * deg;
                out_def += deg;
                i = j;
            }
            tp += now_s() - tb;
        }
#endif
    };

    auto run_read_stream = [&](const string& arm, size_t ri, const string& r,
                               V& out_seeds, V& out_chains, V& out_dir, V& out_def,
                               double& tl, double& tp) {
        double ta = now_s();
        extract_read_seeds_k(r, klen, step, seed_codes, seed_ptrs);
        apply_mask(ri);
        out_seeds += seed_codes.size();
        hash_agg.reset();
        if (arm == "CLMT_v2" || arm == "CDC_v2") {
            const IndexV2& idx = (arm == "CLMT_v2") ? clmt : cdc;
            thits.clear();
            for (auto [p, key] : seed_codes) idx.find_tiles_both(key, p, thits);
            sort(thits.begin(), thits.end());
            double tb = now_s(); tl += tb - ta;
            size_t i = 0;
            while (i < thits.size()) {
                size_t j = i + 1;
                while (j < thits.size() && thits[j] == thits[i]) ++j;
                U mult = U(j - i);
                ++out_chains;
                size_t deg = project_chain_stream_v2(idx, thits[i].tile_id, thits[i].diag, thits[i].strand, mult, hash_agg);
                out_dir += V(mult) * deg;
                out_def += deg;
                i = j;
            }
            tp += now_s() - tb;
        }
#ifndef NO_PF2
        else if (arm == "PF2_unitig_chain") {
            uhits.clear();
            for (auto [p, ptr] : seed_ptrs) {
                U ctg = 0, off = 0; uint8_t fw = 0;
                if (dense_unitig_query_k(pf, ptr, klen, &ctg, &off, &fw)) {
                    int32_t d = fw ? (int32_t(off) - p) : (int32_t(off) + p);
                    uhits.push_back({ctg, d, fw, off, p});
                }
            }
            sort(uhits.begin(), uhits.end());
            double tb = now_s(); tl += tb - ta;
            size_t i = 0;
            while (i < uhits.size()) {
                size_t j = i + 1;
                while (j < uhits.size() && uhits[j].same_chain(uhits[i])) ++j;
                U mult = U(j - i);
                ++out_chains;
                size_t deg = dense_project_votes_stream_k(pf, uhits[i].ctg, uhits[i].rep_off, uhits[i].fw,
                                                          uhits[i].rep_p, mult, klen, &hash_agg, flush_votes_stream_pf);
                out_dir += V(mult) * deg;
                out_def += deg;
                i = j;
            }
            tp += now_s() - tb;
        }
#endif
    };

    vector<string> arms = {"CLMT_v2", "CDC_v2"};
    if (have_pf) arms.push_back("PF2_unitig_chain");

    // 1. Untimed full per-read elementwise tuple equality verification across all arms & stream!
    vector<pair<V, U>> ref_vec, cur_vec;
    V verified_tuples = 0;
    for (size_t ri = 0; ri < reads.size(); ++ri) {
        V s=0, c=0, dr=0, df=0; double tl=0, tp=0;
        run_read_votes("CLMT_v2", ri, reads[ri], s, c, dr, df, tl, tp);
        collapse_to_vec(votes, scratch, ref_vec);
        verified_tuples += ref_vec.size();
        for (const auto& arm : arms) {
            if (arm != "CLMT_v2") {
                run_read_votes(arm, ri, reads[ri], s, c, dr, df, tl, tp);
                collapse_to_vec(votes, scratch, cur_vec);
                if (cur_vec != ref_vec)
                    throw runtime_error("ELEMENTWISE MISMATCH on read " + to_string(ri) + " arm=" + arm);
            }
            run_read_stream(arm, ri, reads[ri], s, c, dr, df, tl, tp);
            hash_agg.finish_to_vec(cur_vec);
            if (cur_vec != ref_vec)
                throw runtime_error("STREAM ELEMENTWISE MISMATCH on read " + to_string(ri) + " arm=" + arm);
        }
    }
    cout << "ELEMENTWISE_VERIFY=PASS reads=" << reads.size() << " verified_tuples=" << verified_tuples << "\n";

    // 2. Timed rotations across all 3 aggregators (radix, hash, stream)
    vector<string> aggs = all_agg ? vector<string>{"radix", "hash", "stream"} : vector<string>{"stream"};
    for (const auto& agg_name : aggs) {
        map<string, vector<double>> tot_times, l_times, p_times, a_times;
        map<string, tuple<V, V, V, V, V>> meta;
        for (int rep = 0; rep < n_reps; ++rep) {
            vector<string> order = arms;
            rotate(order.begin(), order.begin() + (rep % order.size()), order.end());
            if (rep & 1) reverse(order.begin(), order.end());
            for (const auto& arm : order) {
                V seeds=0, chains=0, dir=0, def=0, digest=14695981039346656037ULL;
                double tl=0, tp=0, ta=0;
                double t0 = now_s();
                for (size_t ri = 0; ri < reads.size(); ++ri) {
                    V rh = 0;
                    if (agg_name == "stream") {
                        run_read_stream(arm, ri, reads[ri], seeds, chains, dir, def, tl, tp);
                        double t1 = now_s();
                        rh = hash_agg.finish_commutative_hash();
                        ta += now_s() - t1;
                    } else {
                        run_read_votes(arm, ri, reads[ri], seeds, chains, dir, def, tl, tp);
                        double t1 = now_s();
                        rh = (agg_name == "hash")
                            ? hash_agg.collapse_and_hash_commutative(votes)
                            : collapse_and_hash_radix(votes, scratch);
                        ta += now_s() - t1;
                    }
                    digest = (digest ^ rh) * 1099511628211ULL;
                }
                double dt = now_s() - t0;
                tot_times[arm].push_back(dt);
                l_times[arm].push_back(tl);
                p_times[arm].push_back(tp);
                a_times[arm].push_back(ta);
                meta[arm] = {seeds, chains, dir, def, digest};
            }
        }
        V ref_dig = get<4>(meta[arms[0]]);
        for (const auto& arm : arms) {
            auto [seeds, chains, dir, def, dig] = meta[arm];
            if (dig != ref_dig) throw runtime_error("DIGEST MISMATCH agg=" + agg_name + " arm=" + arm);
            double rho = def ? double(dir) / double(def) : 1.0;
            cout << fixed << setprecision(6)
                 << "VOTE_SUMMARY agg=" << agg_name << " arm=" << arm
                 << " median_s=" << median_val(tot_times[arm])
                 << " lookup_s=" << median_val(l_times[arm])
                 << " project_s=" << median_val(p_times[arm])
                 << " agg_s=" << median_val(a_times[arm])
                 << " seeds=" << seeds << " chains=" << chains
                 << " direct=" << dir << " deferred=" << def
                 << " rho=" << setprecision(4) << rho
                 << " digest=" << hex << dig << dec << "\n";
        }
    }

#ifndef NO_PF2
    if (pf) dense_close(pf);
#endif
    return 0;
}

static int cmd_rss(int argc, char** argv) {
    if (argc < 6) {
        cerr << "usage: bench_v2 rss <clmt|cdc|pf2> <path> <k> <queries.txt> [--packed]\n";
        return 2;
    }
    string arm = argv[2], path = argv[3];
    U klen = U(stoul(argv[4]));
    string q_p = argv[5];
    bool packed = (argc >= 7 && string(argv[6]) == "--packed");
    auto queries = read_lines(q_p, false);

    double t0 = now_s();
    V total_hits = 0;
    double load_s = 0.0, query_s = 0.0;
    if (arm == "clmt" || arm == "cdc") {
        IndexV2 idx;
        idx.load(path, !packed);
        load_s = now_s() - t0;
        double t1 = now_s();
        vector<Hit> h;
        RawBuf<Hit> scratch;
        for (const auto& q : queries) {
            h.clear();
            idx.find_both(code64(q), h);
            order_hits_span(h.data(), h.size(), scratch);
            total_hits += h.size();
        }
        query_s = now_s() - t1;
    }
#ifndef NO_PF2
    else if (arm == "pf2") {
        void* pf = dense_open(path.c_str());
        load_s = now_s() - t0;
        double t1 = now_s();
        RawBuf<Hit> pf_buf, scratch;
        for (const auto& q : queries) {
            pf_buf.len = 0;
            dense_buffer_k(pf, q.data(), klen, &pf_buf, alloc_hits_pf);
            order_hits_span(pf_buf.data, pf_buf.len, scratch);
            total_hits += pf_buf.len;
        }
        query_s = now_s() - t1;
        dense_close(pf);
    }
#endif
    else {
        throw runtime_error("unknown rss arm: " + arm);
    }
    cout << fixed << setprecision(6)
         << "RSS_RUN arm=" << arm << " packed=" << (packed ? 1 : 0)
         << " load_s=" << load_s << " query_s=" << query_s << " hits=" << total_hits << "\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        cerr << "usage: bench_v2 <build|locate|voting|rss> ...\n";
        return 2;
    }
    string sub = argv[1];
    if (sub == "build") return cmd_build(argc, argv);
    if (sub == "locate") return cmd_locate(argc, argv);
    if (sub == "voting") return cmd_voting(argc, argv);
    if (sub == "rss") return cmd_rss(argc, argv);
    throw runtime_error("unknown subcommand: " + sub);
}
