// Suite 2 V2 (Bulletproof): Exact Tile-Space vs. Length-Matched Regular vs. Unitig-Space Chaining
// Addresses every fairness, statistical, and verification critique:
//   - Compares CDC (mean 47.0 bp), REG20, REG47, REG48, PF2_unitig_chain, CDC_per_seed, PF2_per_seed
//   - Zero-copy dense_project_votes FFI for PF2_unitig_chain (zero second k-mer lookup, zero temp buffer copy!)
//   - Untimed full per-read elementwise tuple equality verification across all methods
//   - Balanced cyclic + alternating-reversed execution order across R=5 replications
//   - Reports exact occupied groups |G|, unweighted mean multiplicity, direct sum(m_g c_g), deferred sum(c_g),
//     exact origin-weighted projection ratio rho, and stage-by-stage timing (lookup_chain_s, project_s, agg_s)
#include "index.inc"
#include <cstdlib>

struct WeightedVote {
    V key;   // (ref_id << 33) | (uint32_t(diag + 0x40000000) << 1) | (strand & 1)
    U count;
    U _pad;
    bool operator<(const WeightedVote& o) const { return key < o.key; }
};
static_assert(sizeof(WeightedVote) == 16, "WeightedVote ABI must match Rust #[repr(C)]");

extern "C" {
void dense_close(void*);
void* dense_open(const char*);
uint64_t dense_count(const void*, const char*);
void dense_buffer(const void*, const char*, void*, Hit* (*)(void*, size_t));
uint8_t dense_unitig_query(const void*, const char*, uint32_t*, uint32_t*, uint8_t*);
size_t dense_project_votes(
    const void*, uint32_t, uint32_t, uint8_t, int32_t, uint32_t,
    void*, WeightedVote* (*)(void*, size_t));
size_t dense_project_votes_stream(
    const void*, uint32_t, uint32_t, uint8_t, int32_t, uint32_t,
    void*, void (*)(void*, const WeightedVote*, size_t));
}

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

Hit* alloc_hits_pf(void* ctx, size_t n) {
    return static_cast<RawBuf<Hit>*>(ctx)->alloc_uninit(n);
}

WeightedVote* reserve_votes_pf(void* ctx, size_t add) {
    return static_cast<RawBuf<WeightedVote>*>(ctx)->reserve_append(add);
}

void flush_votes_stream_pf(void* ctx, const WeightedVote* ptr, size_t n);

static inline V pack_vote_key(U ref_id, int32_t diag, U strand) {
    return (V(ref_id) << 33) | (V(U(diag + 0x40000000)) << 1) | V(strand & 1u);
}

struct TileHit {
    U tile_id;
    int32_t diag;
    U strand;
    bool operator<(const TileHit& o) const {
        return tie(tile_id, strand, diag) < tie(o.tile_id, o.strand, o.diag);
    }
    bool operator==(const TileHit& o) const {
        return tile_id == o.tile_id && diag == o.diag && strand == o.strand;
    }
};

struct UnitigHit {
    U ctg; int32_t diag; uint8_t fw; U rep_off; int32_t rep_p;
    bool operator<(const UnitigHit& o) const { return tie(ctg, fw, diag) < tie(o.ctg, o.fw, o.diag); }
    bool same_chain(const UnitigHit& o) const { return ctg == o.ctg && fw == o.fw && diag == o.diag; }
};

struct ChainIndex : Index {
    void find_tiles_only(U full, U strand, int32_t read_pos, vector<TileHit>& out) const {
        auto [anchor, phase] = minimizer(full);
        auto push_t = [&](U id, U x) {
            int32_t d = (strand == 0) ? (int32_t(x) - read_pos) : (int32_t(x) + read_pos);
            out.push_back({id, d, strand});
        };
        if (layout == 2 && binary_search(heavy.begin(), heavy.end(), anchor)) {
            if (!group_keys.empty()) {
                auto it = lower_bound(group_keys.begin(), group_keys.end(), full);
                if (it == group_keys.end() || *it != full) return;
                size_t g = size_t(it - group_keys.begin());
                for (U i = group_starts[g]; i < group_starts[g + 1]; ++i) {
                    U address = group_addresses[i];
                    push_t(address >> 10, address & 1023);
                }
                return;
            }
            for (auto i = lower_bound(direct.begin(), direct.end(), V(full) << 32);
                 i != direct.end() && U(*i >> 32) == full; ++i) {
                U address = U(*i);
                push_t(address >> 10, address & 1023);
            }
            return;
        }
        U bucket = anchor >> lows.width;
        U desired = anchor & ((U(1) << lows.width) - 1);
        U lo = offsets[bucket], end = offsets[bucket + 1], hi = end;
        while (lo < hi) { U mid = lo + (hi - lo) / 2; if (lows.at(mid) < desired) lo = mid + 1; else hi = mid; }
        while (lo < end && lows.at(lo) == desired) {
#if ADDRESSES
            U addr = native_addresses[lo++], id = addr >> 10, pos = addr & 1023;
#else
            U addr = addresses.at(lo++), id = addr >> light_pos_bits, pos = addr & ((U(1) << light_pos_bits) - 1);
#endif
            if (pos < phase) continue;
            U x = pos - phase;
            if (window > 1 && (x >= valid_starts[id] || word_at(id, x) != full)) continue;
            push_t(id, x);
        }
    }

    size_t project_chain_raw(U id, int32_t tile_diag, U strand, U weight, RawBuf<WeightedVote>& out) const {
        U b = origins_begin[id], e = origins_begin[id + 1];
        size_t n = size_t(e - b);
        WeightedVote* dst = out.reserve_append(n);
        if (rule == 3) {
            int32_t vt_m1 = int32_t(valid_starts[id]) - 1;
            for (size_t k = 0; k < n; ++k) {
#if ORIGINS
                auto o = origins[b + k];
#else
                auto o = origin_at(b + k);
#endif
                U off = o[1] >> 1, is_rc = o[1] & 1u;
                int32_t diag = is_rc ? (int32_t(off) + vt_m1 - tile_diag) : (int32_t(off) + tile_diag);
                dst[k] = {pack_vote_key(o[0], diag, strand ^ is_rc), weight, 0};
            }
        } else {
            for (size_t k = 0; k < n; ++k) {
#if ORIGINS
                auto o = origins[b + k];
#else
                auto o = origin_at(b + k);
#endif
                dst[k] = {pack_vote_key(o[0], int32_t(o[1]) + tile_diag, strand), weight, 0};
            }
        }
        return n;
    }

    template <typename Agg>
    size_t project_chain_stream(U id, int32_t tile_diag, U strand, U weight, Agg& agg) const {
        U b = origins_begin[id], e = origins_begin[id + 1];
        size_t n = size_t(e - b);
        WeightedVote buf[512];
        size_t m = 0;
        if (rule == 3) {
            int32_t vt_m1 = int32_t(valid_starts[id]) - 1;
            for (size_t k = 0; k < n; ++k) {
#if ORIGINS
                auto o = origins[b + k];
#else
                auto o = origin_at(b + k);
#endif
                U off = o[1] >> 1, is_rc = o[1] & 1u;
                int32_t diag = is_rc ? (int32_t(off) + vt_m1 - tile_diag) : (int32_t(off) + tile_diag);
                buf[m++] = {pack_vote_key(o[0], diag, strand ^ is_rc), weight, 0};
                if (m == 512) { agg.add_chunk(buf, 512); m = 0; }
            }
        } else {
            for (size_t k = 0; k < n; ++k) {
#if ORIGINS
                auto o = origins[b + k];
#else
                auto o = origin_at(b + k);
#endif
                buf[m++] = {pack_vote_key(o[0], int32_t(o[1]) + tile_diag, strand), weight, 0};
                if (m == 512) { agg.add_chunk(buf, 512); m = 0; }
            }
        }
        if (m) agg.add_chunk(buf, m);
        return n;
    }
};

static vector<string> load_fastq_reads(const vector<string>& paths, size_t max_reads) {
    vector<string> reads;
    for (const auto& p : paths) {
        ifstream f(p);
        if (!f) throw runtime_error("cannot open fastq: " + p);
        string l1, l2, l3, l4;
        while (getline(f, l1) && getline(f, l2) && getline(f, l3) && getline(f, l4)) {
            if (!l2.empty() && l2.back() == '\r') l2.pop_back();
            reads.push_back(move(l2));
            if (max_reads && reads.size() >= max_reads) return reads;
        }
    }
    return reads;
}

static void extract_read_seeds(const string& r, int step, vector<pair<int32_t, U>>& out_codes, vector<pair<int32_t, const char*>>& out_ptrs) {
    out_codes.clear();
    out_ptrs.clear();
    if (r.size() < 15) return;
    if (step > 0) {
        U word = 0;
        int valid_run = 0;
        for (size_t i = 0; i < r.size(); ++i) {
            char c = r[i];
            if (c == 'A' || c == 'C' || c == 'G' || c == 'T') {
                word = ((word << 2) | base4(c)) & 0x3fffffff;
                ++valid_run;
            } else {
                valid_run = 0;
            }
            if (valid_run >= 15) {
                int32_t p = int32_t(i) - 14;
                if (p % step == 0) {
                    out_codes.push_back({p, word});
                    out_ptrs.push_back({p, r.data() + p});
                }
            }
        }
        return;
    }
    int w = -step;
    vector<pair<int32_t, U>> valid;
    vector<U> hashes;
    U word = 0;
    int valid_run = 0;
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
            word = ((word << 2) | base4(c)) & 0x3fffffff;
            ++valid_run;
            if (valid_run >= 15) {
                int32_t p = int32_t(i) - 14;
                U canon = min(word, rev(word));
                valid.push_back({p, word});
                hashes.push_back(mix(canon));
            }
        } else {
            flush_run();
            valid_run = 0;
        }
    }
    flush_run();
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
    unsigned shift = 48; // 2^16 = 65536 slots initial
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
    V collapse_and_hash(const RawBuf<WeightedVote>& v, RawBuf<WeightedVote>& scratch) {
        size_t n = v.len;
        if (n == 0) return 14695981039346656037ULL;
        if (++cur_gen == 0) {
            for (auto& s : tab) s.gen = 0;
            cur_gen = 1;
        }
        touched.clear();
        size_t cap = tab.size(), mask = cap - 1, limit = cap >> 1;
        const WeightedVote* src = v.data;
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
        size_t nd = touched.size();
        WeightedVote* d = distinct.alloc_uninit(nd);
        for (size_t j = 0; j < nd; ++j) {
            const Slot& s = tab[touched[j]];
            d[j] = {s.key, s.count, 0};
        }
        WeightedVote* cur = radix_sort_votes(distinct, scratch);
        V h = 14695981039346656037ULL;
        for (size_t j = 0; j < nd; ++j) {
            V k = cur[j].key;
            U cnt = cur[j].count;
            U ref_id = U(k >> 33);
            int32_t diag = int32_t(U((k >> 1) & 0xffffffffULL) - 0x40000000U);
            U strand = U(k & 1ULL);
            h = (h ^ ref_id) * 1099511628211ULL;
            h = (h ^ U(diag)) * 1099511628211ULL;
            h = (h ^ strand) * 1099511628211ULL;
            h = (h ^ cnt) * 1099511628211ULL;
        }
        return h;
    }
};

void flush_votes_stream_pf(void* ctx, const WeightedVote* ptr, size_t n) {
    static_cast<HashVoteAgg*>(ctx)->add_chunk(ptr, n);
}

static V collapse_and_hash(RawBuf<WeightedVote>& v, RawBuf<WeightedVote>& scratch) {
    size_t n = v.len;
    if (n == 0) return 14695981039346656037ULL;
    WeightedVote* cur = radix_sort_votes(v, scratch);
    V h = 14695981039346656037ULL;
    size_t i = 0;
    while (i < n) {
        V k = cur[i].key;
        U cnt = cur[i].count;
        size_t j = i + 1;
        while (j < n && cur[j].key == k) { cnt += cur[j].count; ++j; }
        U ref_id = U(k >> 33);
        int32_t diag = int32_t(U((k >> 1) & 0xffffffffULL) - 0x40000000U);
        U strand = U(k & 1ULL);
        h = (h ^ ref_id) * 1099511628211ULL;
        h = (h ^ U(diag)) * 1099511628211ULL;
        h = (h ^ strand) * 1099511628211ULL;
        h = (h ^ cnt) * 1099511628211ULL;
        i = j;
    }
    return h;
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

struct RunResult {
    string arm;
    int rep;
    int slot;
    double total_s = 0, lookup_chain_s = 0, project_s = 0, agg_s = 0;
    V seeds = 0, tile_hits = 0, unique_chains = 0, direct_proj = 0, deferred_proj = 0, digest = 0;
};

int main(int argc, char** argv) {
    if (argc < 10) {
        cerr << "usage: exp3_chaining_v2 <cdc.idx> <reg20.idx> <reg47.idx> <reg48.idx> <pf2_dense_dir> <step_or_neg_minw> <max_reads> <reps> <fq1> [fq2 ...]\n";
        return 2;
    }
    string cdc_p = argv[1], r20_p = argv[2], r47_p = argv[3], r48_p = argv[4], pf2_p = argv[5];
    int step = stoi(argv[6]);
    size_t max_reads = stoull(argv[7]);
    int n_reps = stoi(argv[8]);
    string clmt_p;
    bool use_hash_agg = false, use_stream_agg = false, use_all_agg = false, core_only = false, no_reg47 = false;
    V seed_cap = 0;
    U pigeonhole_theta = 0;
    vector<string> fqs;
    for (int i = 9; i < argc; ++i) {
        string a = argv[i];
        if (a == "--clmt" && i + 1 < argc) { clmt_p = argv[++i]; }
        else if (a == "--hash-agg") { use_hash_agg = true; }
        else if (a == "--stream-agg") { use_stream_agg = true; }
        else if (a == "--all-agg") { use_all_agg = true; }
        else if (a == "--core-only") { core_only = true; }
        else if (a == "--no-reg47") { no_reg47 = true; }
        else if (a == "--seed-cap" && i + 1 < argc) { seed_cap = stoull(argv[++i]); }
        else if (a == "--pigeonhole" && i + 1 < argc) { pigeonhole_theta = U(stoul(argv[++i])); }
        else fqs.push_back(a);
    }

    auto reads = load_fastq_reads(fqs, max_reads);
    ChainIndex cdc, r20, r47, r48, clmt;
    cdc.load(cdc_p);
    if (!core_only) {
        r20.load(r20_p);
        if (!no_reg47) r47.load(r47_p);
        r48.load(r48_p);
    } else if (!no_reg47) {
        r47.load(r47_p);
    }
    bool have_clmt = !clmt_p.empty();
    if (have_clmt) clmt.load(clmt_p);
    void* pf = dense_open(pf2_p.c_str());

    vector<pair<int32_t, U>> seed_codes;
    vector<pair<int32_t, const char*>> seed_ptrs;
    vector<Hit> hits;
    RawBuf<Hit> pf_buf;
    vector<TileHit> thits;
    vector<UnitigHit> uhits;
    RawBuf<WeightedVote> votes, scratch;
    HashVoteAgg hash_agg;
    hits.reserve(65536); thits.reserve(4096); uhits.reserve(4096);

    // Precompute shared exact total-hit seed mask outside the timed region when --seed-cap is given
    vector<vector<uint8_t>> seed_keep;
    if (seed_cap > 0) {
        seed_keep.resize(reads.size());
        vector<V> all_hits;
        V total_seeds = 0, kept_seeds = 0, total_hits = 0, kept_hits = 0;
        for (size_t ri = 0; ri < reads.size(); ++ri) {
            extract_read_seeds(reads[ri], step, seed_codes, seed_ptrs);
            auto& mk = seed_keep[ri];
            mk.resize(seed_codes.size());
            for (size_t j = 0; j < seed_codes.size(); ++j) {
                U key = seed_codes[j].second;
                V hc = cdc.count_origins(key) + cdc.count_origins(rev(key));
                V hp = dense_count(pf, seed_ptrs[j].second);
                if (hc != hp) {
                    throw runtime_error("SEED_CAP count mismatch between CDC and PF2: " + to_string(hc) + " vs " + to_string(hp));
                }
                all_hits.push_back(hc);
                ++total_seeds;
                total_hits += hc;
                if (hc <= seed_cap) {
                    mk[j] = 1;
                    ++kept_seeds;
                    kept_hits += hc;
                } else {
                    mk[j] = 0;
                }
            }
        }
        sort(all_hits.begin(), all_hits.end());
        auto qtile = [&](double p) -> V {
            if (all_hits.empty()) return 0;
            size_t idx = min(all_hits.size() - 1, size_t(p * double(all_hits.size() - 1)));
            return all_hits[idx];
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

    auto apply_seed_mask = [&](size_t ri) {
        if (seed_cap == 0) return;
        const auto& mk = seed_keep[ri];
        size_t dst = 0;
        for (size_t j = 0; j < seed_codes.size(); ++j) {
            if (mk[j]) {
                seed_codes[dst] = seed_codes[j];
                seed_ptrs[dst] = seed_ptrs[j];
                ++dst;
            }
        }
        seed_codes.resize(dst);
        seed_ptrs.resize(dst);
    };

    auto arm_pigeonhole_min = [&](const string& arm, size_t read_len) -> U {
        if (pigeonhole_theta == 0 || read_len < 15) return 1;
        U vmin = 1;
        if (arm == "CLMT_tile_chain") vmin = 24;
        else if (arm == "CDC_tile_chain") vmin = 32;
        else if (arm == "REG47_tile_chain") vmin = 47;
        else if (arm == "REG48_tile_chain") vmin = 48;
        else if (arm == "REG20_tile_chain") vmin = 20;
        else return 1;
        U W = U(read_len - 15 + 1);
        U Kmax = (W <= 1) ? 1 : ((W - 2) / vmin + 2);
        return (pigeonhole_theta + Kmax - 1) / Kmax;
    };

    auto run_read_into_votes = [&](const string& arm, size_t ri, const string& r, V& out_seeds, V& out_thits, V& out_chains, V& out_dir, V& out_def, double& tl, double& tp) {
        double ta = now();
        extract_read_seeds(r, step, seed_codes, seed_ptrs);
        apply_seed_mask(ri);
        out_seeds += seed_codes.size();
        votes.clear();
        if (arm == "CDC_per_seed") {
            double tb = now(); tl += tb - ta;
            for (auto [p, key] : seed_codes) {
                hits.clear();
                cdc.find(key, 0, hits);
                cdc.find(rev(key), 1, hits);
                size_t n = hits.size();
                out_dir += n; out_def += n;
                WeightedVote* dst = votes.reserve_append(n);
                for (size_t k = 0; k < n; ++k) {
                    const auto& h = hits[k];
                    int32_t d = (h[2] == 0) ? (int32_t(h[1]) - p) : (int32_t(h[1]) + p);
                    dst[k] = {pack_vote_key(h[0], d, h[2]), 1, 0};
                }
            }
            tp += now() - tb;
        } else if (arm == "PF2_per_seed") {
            double tb = now(); tl += tb - ta;
            for (auto [p, ptr] : seed_ptrs) {
                pf_buf.clear();
                dense_buffer(pf, ptr, &pf_buf, alloc_hits_pf);
                size_t n = pf_buf.len;
                out_dir += n; out_def += n;
                WeightedVote* dst = votes.reserve_append(n);
                for (size_t k = 0; k < n; ++k) {
                    const auto& h = pf_buf.data[k];
                    int32_t d = (h[2] == 0) ? (int32_t(h[1]) - p) : (int32_t(h[1]) + p);
                    dst[k] = {pack_vote_key(h[0], d, h[2]), 1, 0};
                }
            }
            tp += now() - tb;
        } else if (arm == "PF2_unitig_chain") {
            uhits.clear();
            for (auto [p, ptr] : seed_ptrs) {
                uint32_t ctg = 0, off = 0; uint8_t fw = 0;
                if (dense_unitig_query(pf, ptr, &ctg, &off, &fw)) {
                    int32_t d = fw ? (int32_t(off) - p) : (int32_t(off) + p);
                    uhits.push_back({ctg, d, fw, off, p});
                }
            }
            out_thits += uhits.size();
            sort(uhits.begin(), uhits.end());
            double tb = now(); tl += tb - ta;
            size_t i = 0;
            while (i < uhits.size()) {
                size_t j = i + 1;
                while (j < uhits.size() && uhits[j].same_chain(uhits[i])) ++j;
                U weight = U(j - i);
                ++out_chains;
                size_t emitted = dense_project_votes(pf, uhits[i].ctg, uhits[i].rep_off, uhits[i].fw, uhits[i].rep_p, weight, &votes, reserve_votes_pf);
                out_def += emitted;
                out_dir += V(weight) * emitted;
                i = j;
            }
            tp += now() - tb;
        } else {
            const ChainIndex& idx = (arm == "CLMT_tile_chain") ? clmt : (arm == "CDC_tile_chain") ? cdc : (arm == "REG20_tile_chain") ? r20 : (arm == "REG47_tile_chain") ? r47 : r48;
            thits.clear();
            for (auto [p, key] : seed_codes) {
                idx.find_tiles_only(key, 0, p, thits);
                idx.find_tiles_only(rev(key), 1, p, thits);
            }
            out_thits += thits.size();
            sort(thits.begin(), thits.end());
            double tb = now(); tl += tb - ta;
            U m_min = arm_pigeonhole_min(arm, r.size());
            size_t i = 0;
            while (i < thits.size()) {
                size_t j = i + 1;
                while (j < thits.size() && thits[j] == thits[i]) ++j;
                U weight = U(j - i);
                if (weight >= m_min) {
                    ++out_chains;
                    size_t emitted = idx.project_chain_raw(thits[i].tile_id, thits[i].diag, thits[i].strand, weight, votes);
                    out_def += emitted;
                    out_dir += V(weight) * emitted;
                }
                i = j;
            }
            tp += now() - tb;
        }
    };

    auto run_read_stream_into_hash = [&](const string& arm, size_t ri, const string& r, V& out_seeds, V& out_thits, V& out_chains, V& out_dir, V& out_def, double& tl, double& tp) {
        double ta = now();
        extract_read_seeds(r, step, seed_codes, seed_ptrs);
        apply_seed_mask(ri);
        out_seeds += seed_codes.size();
        hash_agg.reset();
        if (arm == "PF2_unitig_chain") {
            uhits.clear();
            for (auto [p, ptr] : seed_ptrs) {
                uint32_t ctg = 0, off = 0; uint8_t fw = 0;
                if (dense_unitig_query(pf, ptr, &ctg, &off, &fw)) {
                    int32_t d = fw ? (int32_t(off) - p) : (int32_t(off) + p);
                    uhits.push_back({ctg, d, fw, off, p});
                }
            }
            out_thits += uhits.size();
            sort(uhits.begin(), uhits.end());
            double tb = now(); tl += tb - ta;
            size_t i = 0;
            while (i < uhits.size()) {
                size_t j = i + 1;
                while (j < uhits.size() && uhits[j].same_chain(uhits[i])) ++j;
                U weight = U(j - i);
                ++out_chains;
                size_t emitted = dense_project_votes_stream(pf, uhits[i].ctg, uhits[i].rep_off, uhits[i].fw, uhits[i].rep_p, weight, &hash_agg, flush_votes_stream_pf);
                out_def += emitted;
                out_dir += V(weight) * emitted;
                i = j;
            }
            tp += now() - tb;
        } else if (arm == "CDC_per_seed" || arm == "PF2_per_seed") {
            double tb = now(); tl += tb - ta;
            votes.clear();
            if (arm == "CDC_per_seed") {
                for (auto [p, key] : seed_codes) {
                    hits.clear(); cdc.find(key, 0, hits); cdc.find(rev(key), 1, hits);
                    size_t n = hits.size(); out_dir += n; out_def += n;
                    WeightedVote buf[512]; size_t m = 0;
                    for (size_t k = 0; k < n; ++k) {
                        const auto& h = hits[k];
                        int32_t d = (h[2] == 0) ? (int32_t(h[1]) - p) : (int32_t(h[1]) + p);
                        buf[m++] = {pack_vote_key(h[0], d, h[2]), 1, 0};
                        if (m == 512) { hash_agg.add_chunk(buf, 512); m = 0; }
                    }
                    if (m) hash_agg.add_chunk(buf, m);
                }
            } else {
                for (auto [p, ptr] : seed_ptrs) {
                    pf_buf.clear(); dense_buffer(pf, ptr, &pf_buf, alloc_hits_pf);
                    size_t n = pf_buf.len; out_dir += n; out_def += n;
                    WeightedVote buf[512]; size_t m = 0;
                    for (size_t k = 0; k < n; ++k) {
                        const auto& h = pf_buf.data[k];
                        int32_t d = (h[2] == 0) ? (int32_t(h[1]) - p) : (int32_t(h[1]) + p);
                        buf[m++] = {pack_vote_key(h[0], d, h[2]), 1, 0};
                        if (m == 512) { hash_agg.add_chunk(buf, 512); m = 0; }
                    }
                    if (m) hash_agg.add_chunk(buf, m);
                }
            }
            tp += now() - tb;
        } else {
            const ChainIndex& idx = (arm == "CLMT_tile_chain") ? clmt : (arm == "CDC_tile_chain") ? cdc : (arm == "REG20_tile_chain") ? r20 : (arm == "REG47_tile_chain") ? r47 : r48;
            thits.clear();
            for (auto [p, key] : seed_codes) {
                idx.find_tiles_only(key, 0, p, thits);
                idx.find_tiles_only(rev(key), 1, p, thits);
            }
            out_thits += thits.size();
            sort(thits.begin(), thits.end());
            double tb = now(); tl += tb - ta;
            U m_min = arm_pigeonhole_min(arm, r.size());
            size_t i = 0;
            while (i < thits.size()) {
                size_t j = i + 1;
                while (j < thits.size() && thits[j] == thits[i]) ++j;
                U weight = U(j - i);
                if (weight >= m_min) {
                    ++out_chains;
                    size_t emitted = idx.project_chain_stream(thits[i].tile_id, thits[i].diag, thits[i].strand, weight, hash_agg);
                    out_def += emitted;
                    out_dir += V(weight) * emitted;
                }
                i = j;
            }
            tp += now() - tb;
        }
    };

    vector<string> arms;
    if (core_only) {
        if (have_clmt) arms.push_back("CLMT_tile_chain");
        arms.push_back("CDC_tile_chain");
        if (!no_reg47) arms.push_back("REG47_tile_chain");
        arms.push_back("PF2_unitig_chain");
    } else {
        arms = {
            "CDC_tile_chain", "REG48_tile_chain", "REG20_tile_chain",
            "PF2_unitig_chain", "CDC_per_seed", "PF2_per_seed"
        };
        if (!no_reg47) arms.insert(arms.begin() + 1, "REG47_tile_chain");
        if (have_clmt) arms.insert(arms.begin(), "CLMT_tile_chain");
    }

    vector<string> agg_modes;
    if (use_all_agg) agg_modes = {"radix", "hash", "stream"};
    else if (use_stream_agg) agg_modes = {"stream"};
    else if (use_hash_agg) agg_modes = {"hash"};
    else agg_modes = {"radix"};

    bool check_hash_vec = use_all_agg || use_hash_agg || use_stream_agg;
    bool check_stream_vec = use_all_agg || use_stream_agg;

    // 1. UNTIMED DIRECT ELEMENTWISE PER-READ VERIFICATION ACROSS EVERY SINGLE READ, ALL ARMS, AND ALL AGGREGATORS
    vector<pair<V, U>> ref_vec, cur_vec;
    V verified_tuples = 0;
    for (size_t ri = 0; ri < reads.size(); ++ri) {
        V s0 = 0, t0 = 0, c0 = 0, d0 = 0, f0 = 0; double a0 = 0, b0 = 0;
        run_read_into_votes("CDC_per_seed", ri, reads[ri], s0, t0, c0, d0, f0, a0, b0);
        if (check_hash_vec) {
            hash_agg.reset();
            if (votes.len) hash_agg.add_chunk(votes.data, votes.len);
            hash_agg.finish_to_vec(cur_vec);
        }
        collapse_to_vec(votes, scratch, ref_vec);
        if (check_hash_vec && cur_vec != ref_vec) {
            throw runtime_error("HASH AGG ELEMENTWISE MISMATCH on read " + to_string(ri));
        }
        verified_tuples += ref_vec.size();
        for (const auto& arm : arms) {
            if (arm == "CDC_per_seed") continue;
            V s1 = 0, t1 = 0, c1 = 0, d1 = 0, f1 = 0; double a1 = 0, b1 = 0;
            run_read_into_votes(arm, ri, reads[ri], s1, t1, c1, d1, f1, a1, b1);
            collapse_to_vec(votes, scratch, cur_vec);
            if (pigeonhole_theta == 0 && cur_vec != ref_vec) {
                throw runtime_error("ELEMENTWISE MISMATCH on read " + to_string(ri) + " arm=" + arm +
                                    " got=" + to_string(cur_vec.size()) + " exp=" + to_string(ref_vec.size()));
            }
            if (pigeonhole_theta > 0) {
                // Verify ZERO false negatives for every diagonal with weight >= pigeonhole_theta!
                size_t qi = 0;
                for (const auto& kv : ref_vec) {
                    if (kv.second < pigeonhole_theta) continue;
                    while (qi < cur_vec.size() && cur_vec[qi].first < kv.first) ++qi;
                    if (qi >= cur_vec.size() || cur_vec[qi].first != kv.first) {
                        throw runtime_error("PIGEONHOLE FALSE NEGATIVE on read " + to_string(ri) + " arm=" + arm);
                    }
                }
            }
            if (check_stream_vec) {
                V s2 = 0, t2 = 0, c2 = 0, d2 = 0, f2 = 0; double a2 = 0, b2 = 0;
                run_read_stream_into_hash(arm, ri, reads[ri], s2, t2, c2, d2, f2, a2, b2);
                hash_agg.finish_to_vec(cur_vec);
                if (pigeonhole_theta == 0 && cur_vec != ref_vec) {
                    throw runtime_error("STREAM HASH ELEMENTWISE MISMATCH on read " + to_string(ri) + " arm=" + arm);
                }
            }
        }
    }
    cout << "ELEMENTWISE_VERIFIED reads=" << reads.size() << " total_distinct_vote_tuples=" << verified_tuples
         << " arms=" << arms.size() << " aggs=" << agg_modes.size() << "\n";

    // 2. ROTATED TIMED REPLICATIONS (cyclic shift + alternating reversal on odd reps)
    size_t na = arms.size();
    for (const string& agg_mode : agg_modes) {
        V ref_digest = 0;
        bool have_ref_digest = false;
        for (int rep = 0; rep < n_reps; ++rep) {
            vector<string> order;
            for (size_t i = 0; i < na; ++i) order.push_back(arms[(rep + i) % na]);
            if (rep % 2 == 1) reverse(order.begin(), order.end());
            for (size_t slot = 0; slot < na; ++slot) {
                const string& arm = order[slot];
                RunResult rr;
                rr.arm = arm; rr.rep = rep; rr.slot = int(slot);
                for (size_t ri = 0; ri < reads.size(); ++ri) {
                    const auto& r = reads[ri];
                    V rh = 0;
                    if (agg_mode == "stream") {
                        run_read_stream_into_hash(arm, ri, r, rr.seeds, rr.tile_hits, rr.unique_chains, rr.direct_proj, rr.deferred_proj, rr.lookup_chain_s, rr.project_s);
                        double tc = now();
                        rh = hash_agg.finish_commutative_hash();
                        rr.agg_s += now() - tc;
                    } else {
                        run_read_into_votes(arm, ri, r, rr.seeds, rr.tile_hits, rr.unique_chains, rr.direct_proj, rr.deferred_proj, rr.lookup_chain_s, rr.project_s);
                        double tc = now();
                        rh = (agg_mode == "hash") ? hash_agg.collapse_and_hash_commutative(votes) : collapse_and_hash(votes, scratch);
                        rr.agg_s += now() - tc;
                    }
                    rr.digest ^= rh + 0x9e3779b97f4a7c15ULL + (rr.digest << 6) + (rr.digest >> 2);
                }
                rr.total_s = rr.lookup_chain_s + rr.project_s + rr.agg_s;
                if (pigeonhole_theta == 0) {
                    if (!have_ref_digest) { ref_digest = rr.digest; have_ref_digest = true; }
                    else if (rr.digest != ref_digest) throw runtime_error("TIMED DIGEST MISMATCH on " + arm + " agg=" + agg_mode);
                }
                cout << fixed << setprecision(5)
                     << "ROW agg=" << agg_mode << " rep=" << rr.rep << " slot=" << rr.slot << " arm=" << rr.arm
                     << " time=" << rr.total_s << " lookup_chain_s=" << rr.lookup_chain_s
                     << " project_s=" << rr.project_s << " agg_s=" << rr.agg_s
                     << " seeds=" << rr.seeds << " tile_hits=" << rr.tile_hits
                     << " unique_chains=" << rr.unique_chains
                     << " direct_proj=" << rr.direct_proj << " deferred_proj=" << rr.deferred_proj
                     << " digest=" << rr.digest << "\n";
            }
        }
    }
    dense_close(pf);
    return 0;
}
