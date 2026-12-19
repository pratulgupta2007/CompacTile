#pragma once
// TessLocate V2 (U1 + U2):
//   - Single-Lookup Canonical Layer 2 (min(q, rc(q)) with 1-bit dir; 1 lookup/seed instead of 2)
//   - Branchless Split-Origin Layout for CLMT (forward origins then RC origins; 0 per-origin branch/shift, 1 fewer bit/origin!)
//   - Full 64-bit key & tile-ID support (any odd k in [11, 31], T < 2^32 tiles, zero 2^22 cap!)
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace tessv2 {
using namespace std;
using U = uint32_t;
using V = uint64_t;
using Hit = array<U, 3>;

inline double now_s() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }

inline U base4(char c) {
    switch (c) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default: throw runtime_error("non-ACGT base in sequence");
    }
}

inline V code64(string_view s) {
    V v = 0;
    for (char c : s) v = (v << 2) | base4(c);
    return v;
}

inline V rev64(V v, U k) {
    v = ~v;
    v = ((v & 0x3333333333333333ULL) << 2) | ((v >> 2) & 0x3333333333333333ULL);
    v = ((v & 0x0F0F0F0F0F0F0F0FULL) << 4) | ((v >> 4) & 0x0F0F0F0F0F0F0F0FULL);
    v = __builtin_bswap64(v);
    return v >> (64u - 2u * k);
}

inline string rc_str(string s) {
    reverse(s.begin(), s.end());
    for (char& c : s) c = "TGCA"[base4(c)];
    return s;
}

inline U mix32(U x) {
    x ^= x >> 16; x *= 0x7feb352du;
    x ^= x >> 15; x *= 0x846ca68bu;
    return x ^ (x >> 16);
}

inline V mix64(V x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

template <class T> inline void put_val(ostream& f, const T& x) { f.write((const char*)&x, sizeof(x)); }
template <class T> inline void get_val(istream& f, T& x) { f.read((char*)&x, sizeof(x)); }
template <class T> inline void dump_vec(ostream& f, const vector<T>& v) {
    put_val(f, V(v.size()));
    if (!v.empty()) f.write((const char*)v.data(), v.size() * sizeof(T));
}
template <class T> inline void take_vec(istream& f, vector<T>& v) {
    V n = 0; get_val(f, n);
    v.resize(n);
    if (n) f.read((char*)v.data(), n * sizeof(T));
}

inline U bits_for(V x) {
    return x == 0 ? 1u : U(64 - __builtin_clzll(x));
}

struct PackedWords64 {
    U width = 0;
    vector<V> words;
    void allocate(size_t n, U bits) {
        width = bits;
        words.assign((V(n) * bits + 63) / 64 + 2, 0);
    }
    inline void set(size_t i, V value) {
        if (width == 0) return;
        V bit = V(i) * width;
        size_t pos = size_t(bit >> 6);
        unsigned shift = unsigned(bit & 63);
        words[pos] |= value << shift;
        if (shift + width > 64) words[pos + 1] |= value >> (64 - shift);
    }
    inline V at(size_t i) const {
        if (width == 0) return 0;
        V bit = V(i) * width;
        size_t pos = size_t(bit >> 6);
        unsigned shift = unsigned(bit & 63);
        V res = words[pos] >> shift;
        if (shift + width > 64) res |= words[pos + 1] << (64 - shift);
        return (width == 64) ? res : (res & ((V(1) << width) - 1ULL));
    }
    void save(ostream& f) const { put_val(f, width); dump_vec(f, words); }
    void load(istream& f) { get_val(f, width); take_vec(f, words); }
};

struct TileBuild {
    string seq;
    U owned = 0;
    vector<array<U, 2>> occ_fwd;
    vector<array<U, 2>> occ_rc;
};

struct TileHit {
    U tile_id;
    int64_t diag;
    U strand;
    bool operator<(const TileHit& o) const {
        if (tile_id != o.tile_id) return tile_id < o.tile_id;
        if (diag != o.diag) return diag < o.diag;
        return strand < o.strand;
    }
    bool operator==(const TileHit& o) const {
        return tile_id == o.tile_id && diag == o.diag && strand == o.strand;
    }
};

struct IndexV2 {
    // rule: 3 = CLMT, 0 = Forward CDC, 1 = Fixed-stride regular
    int rule = 3;
    U stride = 47;
    U seed_length = 15; // odd in [11, 31]
    U window = 4;       // minimizer window in [1, seed_length - 1] (e.g. 4 for k=15, 13 for k=31)
    U minimum = 32, modulus = 16, maximum = 256;
    U clmt_s = 16, clmt_r = 23;
    U heavy_thresh = 64;

    // Flat tile DNA & origins (split branchlessly into fwd then rc!)
    vector<V> bases_begin;       // 64-bit base offsets (no 4 Gbp distinct-tile DNA cap)
    vector<U> valid_starts;
    vector<V> dna;
    vector<U> origins_begin;
    vector<U> origins_rc_split;  // [origins_begin[t], origins_rc_split[t]) = fwd; [origins_rc_split[t], origins_begin[t+1]) = rc
    PackedWords64 run_ids, positions;
    vector<array<U, 2>> origins; // decoded origins (optional)

    // Layer 2: Single-Lookup Canonical Two-Tier Directory
    vector<V> heavy;             // sorted canonical minimizer anchors promoted to heavy
    vector<V> group_keys;        // sorted canonical full k-mers for heavy anchors
    vector<U> group_starts;      // CSR starts into group_addresses
    vector<V> group_addresses;   // packed (V(id) << 11) | (V(x) << 1) | V(dir)

    vector<U> offsets;           // prefix bucket offsets (size = (1 << prefix_bits) + 1)
    PackedWords64 lows;          // suffix of canonical minimizer anchor
    PackedWords64 addresses;     // packed (V(id) << (light_pos_bits + 1)) | (V(pos) << 1) | V(dir)
    vector<V> native_addresses;  // decoded (V(id) << 11) | (V(pos) << 1) | V(dir)
    U light_pos_bits = 10;
    bool packed_directory = false;
    bool decoded_mode = true;
    bool inline_flanks_w4 = false;

    void pack_inline_flanks_w4() {
        inline_flanks_w4 = false;
        if (!decoded_mode || window != 4 || native_addresses.empty()) return;
        const U m_len = seed_length + 1 - window;
        auto base_at = [&](U id, U p) -> V {
            V at = bases_begin[id] + p;
            return (dna[at >> 5] >> (62u - 2u * unsigned(at & 31ULL))) & 3ULL;
        };
        for (V& a : native_addresses) {
            U id = U(a >> 11), pos = U((a >> 1) & 1023ULL);
            U tlen = valid_starts[id] + seed_length - 1u;
            U la = min<U>(3u, pos);
            U ra = (pos + m_len <= tlen) ? min<U>(3u, tlen - (pos + m_len)) : 0u;
            V lb = 0, rb = 0;
            for (U i = 0; i < la; ++i) lb |= base_at(id, pos - 1 - i) << (2 * i);
            for (U i = 0; i < ra; ++i) rb |= base_at(id, pos + m_len + i) << (2 * i);
            a = (a & ((1ULL << 43) - 1ULL)) | (lb << 43) | (rb << 49) | (V(la) << 55) | (V(ra) << 57);
        }
        inline_flanks_w4 = true;
    }

    vector<TileBuild> tiles;

    static void split_long_span(string_view s, U a, U b, U M, vector<U>& out) {
        if (b - a <= M) return;
        U len = b - a, mid;
        if ((len & 1u) == 0) mid = a + (len >> 1);
        else {
            string_view sub = s.substr(a, len);
            bool fwd_smaller = false;
            for (U i = 0; i < len; ++i) {
                U f = base4(sub[i]), r = 3u ^ base4(sub[len - 1 - i]);
                if (f != r) { fwd_smaller = (f < r); break; }
            }
            mid = fwd_smaller ? (a + (len >> 1)) : (a + (len >> 1) + 1);
        }
        split_long_span(s, a, mid, M, out);
        out.push_back(mid);
        split_long_span(s, mid, b, M, out);
    }

    vector<U> clmt_cuts(string_view s) const {
        if (clmt_s == 0 || (clmt_s & 1u) || clmt_s > 16) throw runtime_error("clmt_s must be even in [2,16]");
        if (clmt_r < 1) throw runtime_error("clmt_r must be >= 1");
        if (2 * clmt_r + clmt_s < seed_length + 1) throw runtime_error("clmt requires 2*r + s >= k + 1");
        if (maximum < 2 || maximum + seed_length > 1024) throw runtime_error("clmt maximum must satisfy 2 <= M <= 1024 - k");
        if (s.size() >= (1ULL << 31)) throw runtime_error("single run >= 2^31 bp");
        U N = U(s.size()), h = (seed_length - 1) / 2, sh = clmt_s / 2;
        if (N < seed_length) return {};
        vector<U> cuts;
        cuts.push_back(h);
        if (N >= clmt_s) {
            U num_gaps = N - clmt_s + 1;
            vector<U> hashes(num_gaps);
            U fw = 0, rcw = 0, shift_top = 2 * (clmt_s - 1);
            U fw_mask = (clmt_s == 16) ? ~U(0) : ((U(1) << (2 * clmt_s)) - 1u);
            for (U idx = 0; idx < N; ++idx) {
                U b = base4(s[idx]);
                fw = ((fw << 2) | b) & fw_mask;
                rcw = (rcw >> 2) | ((3u ^ b) << shift_top);
                if (idx + 1 >= clmt_s) hashes[idx + 1 - clmt_s] = mix32(min(fw, rcw));
            }
            U Wwin = 2 * clmt_r + 1;
            if (num_gaps >= Wwin) {
                deque<U> dq;
                for (U right = 0; right < num_gaps; ++right) {
                    while (!dq.empty() && hashes[dq.back()] > hashes[right]) dq.pop_back();
                    dq.push_back(right);
                    if (right + 1 >= Wwin) {
                        U left = right + 1 - Wwin;
                        while (dq.front() < left) dq.pop_front();
                        U center = left + clmt_r;
                        if (dq.front() == center && (dq.size() == 1 || hashes[dq[1]] > hashes[center])) {
                            U gap_pos = center + sh;
                            if (gap_pos > h && gap_pos < N - h) cuts.push_back(gap_pos);
                        }
                    }
                }
            }
        }
        cuts.push_back(N - h);
        vector<U> final_cuts;
        final_cuts.reserve(cuts.size());
        final_cuts.push_back(cuts[0]);
        for (size_t i = 0; i + 1 < cuts.size(); ++i) {
            split_long_span(s, cuts[i], cuts[i + 1], maximum, final_cuts);
            final_cuts.push_back(cuts[i + 1]);
        }
        return final_cuts;
    }

    inline V word_at(U id, U pos) const {
        V at = bases_begin[id] + pos;
        unsigned shift = unsigned(2 * (at & 31ULL));
        V word = dna[at >> 5] << shift;
        if (shift > 64u - 2u * seed_length) word |= dna[(at >> 5) + 1] >> (64u - shift);
        return word >> (64u - 2u * seed_length);
    }

    inline pair<V, U> minimizer64(V cw) const {
        const U m_len = seed_length + 1 - window;
        const V mask = (V(1) << (2 * m_len)) - 1ULL;
        U phase = 0;
        V anchor = (cw >> (2 * (window - 1))) & mask;
        V best = mix64(anchor);
        for (U i = 1; i < window; ++i) {
            V next = (cw >> (2 * (window - 1 - i))) & mask;
            V rank = mix64(next);
            if (rank < best) { phase = i; anchor = next; best = rank; }
        }
        return {anchor, phase};
    }

    void build(const vector<string>& ref) {
        if ((seed_length & 1u) == 0 || seed_length < 11 || seed_length > 31)
            throw runtime_error("seed_length must be odd in [11,31]");
        if (window < 1 || window >= seed_length) throw runtime_error("window must be in [1,seed_length-1]");
        tiles.clear();
        if (rule == 3) {
            U half = (seed_length - 1) / 2;
            unordered_map<string, U> cids;
            for (U h = 0; h < ref.size(); ++h) {
                const auto& s = ref[h];
                if (s.size() < seed_length) continue;
                auto cuts = clmt_cuts(s);
                for (size_t i = 0; i + 1 < cuts.size(); ++i) {
                    U ca = cuts[i], cb = cuts[i + 1], n = cb - ca;
                    U ext_start = ca - half, ext_len = n + seed_length - 1;
                    string sub = s.substr(ext_start, ext_len);
                    string rsub = rc_str(sub);
                    bool is_rc = (rsub < sub);
                    string key = is_rc ? move(rsub) : move(sub);
                    auto [it, added] = cids.try_emplace(move(key), U(tiles.size()));
                    if (added) tiles.push_back({it->first, n, {}, {}});
                    if (is_rc) tiles[it->second].occ_rc.push_back({h, ext_start});
                    else tiles[it->second].occ_fwd.push_back({h, ext_start});
                }
            }
            cids.clear();
        } else {
            unordered_map<string, U> cids;
            for (U h = 0; h < ref.size(); ++h) {
                const auto& s = ref[h];
                if (s.size() < seed_length) continue;
                if (s.size() >= (1ULL << 31)) throw runtime_error("single run >= 2^31 bp");
                U start = 0;
                V rk = 0;
                const V rmask = (V(1) << 30) - 1ULL; // 15-mer rolling hash for CDC compatibility
                U N = U(s.size());
                for (U end = 1; end <= N; ++end) {
                    rk = ((rk << 2) | base4(s[end - 1])) & rmask;
                    U n = end - start;
                    bool cut = (rule == 0)
                        ? (end == N || n == maximum || (n >= minimum && (mix32(U(rk)) % modulus == 0)))
                        : (end == N || n == stride);
                    if (!cut) continue;
                    // For tail tiles shorter than seed_length, valid_starts becomes 0 naturally
                    if (start + seed_length <= N) {
                        U ext_len = min<U>(n + seed_length - 1, N - start);
                        U owned = ext_len - seed_length + 1;
                        string ctx = s.substr(start, ext_len);
                        auto [it, added] = cids.try_emplace(move(ctx), U(tiles.size()));
                        if (added) tiles.push_back({it->first, owned, {}, {}});
                        tiles[it->second].occ_fwd.push_back({h, start});
                    }
                    start = end;
                }
            }
            cids.clear();
        }
        finalize_tables();
    }

    void finalize_tables() {
        inline_flanks_w4 = false;
        decoded_mode = true;
        // 1. Pack tile DNA & split origins
        V total_bases = 0;
        V total_origins = 0;
        bases_begin.clear(); valid_starts.clear(); origins_begin.clear(); origins_rc_split.clear(); origins.clear(); dna.clear();
        bases_begin.reserve(tiles.size());
        valid_starts.reserve(tiles.size());
        origins_begin.reserve(tiles.size() + 1);
        origins_rc_split.reserve(tiles.size());
        for (const auto& t : tiles) total_origins += t.occ_fwd.size() + t.occ_rc.size();
        if (total_origins > UINT32_MAX) throw runtime_error("total origins exceed 32-bit index");
        origins.reserve(total_origins);

        for (const auto& t : tiles) {
            bases_begin.push_back(total_bases);
            origins_begin.push_back(U(origins.size()));
            origins.insert(origins.end(), t.occ_fwd.begin(), t.occ_fwd.end());
            origins_rc_split.push_back(U(origins.size()));
            origins.insert(origins.end(), t.occ_rc.begin(), t.occ_rc.end());
            U n = U(min<size_t>(t.owned + seed_length - 1, t.seq.size()));
            U vs = (n < seed_length) ? 0u : (n - seed_length + 1u);
            valid_starts.push_back(vs);
            if (vs > 0) {
                dna.resize(size_t((total_bases + n + 31) / 32) + 2, 0);
                for (U j = 0; j < n; ++j) {
                    V at = total_bases + j;
                    dna[at >> 5] |= V(base4(t.seq[j])) << (62u - 2u * unsigned(at & 31ULL));
                }
                total_bases += n;
            }
        }
        origins_begin.push_back(U(origins.size()));
        vector<TileBuild>().swap(tiles);

        // Encode packed origins for disk
        U max_run = 0, max_pos = 0;
        for (const auto& o : origins) { max_run = max(max_run, o[0]); max_pos = max(max_pos, o[1]); }
        run_ids.allocate(origins.size(), bits_for(max_run));
        positions.allocate(origins.size(), bits_for(max_pos));
        for (size_t i = 0; i < origins.size(); ++i) {
            run_ids.set(i, origins[i][0]);
            positions.set(i, origins[i][1]);
        }

        // 2. Build Single-Lookup Canonical Layer 2 Postings
        const U m_len = seed_length + 1 - window;
        vector<pair<V, V>> post;
        for (U id = 0; id < valid_starts.size(); ++id) {
            U n = valid_starts[id];
            if (n == 0) continue;
            U prev_p0 = UINT32_MAX, prev_p1 = UINT32_MAX;
            for (U x = 0; x < n; ++x) {
                V w = word_at(id, x);
                V rw = rev64(w, seed_length);
                U dir = (rw < w) ? 1u : 0u;
                V cw = dir ? rw : w;
                auto [anchor, phase] = minimizer64(cw);
                U pos = dir ? (x + (seed_length - m_len - phase)) : (x + phase);
                if (pos >= 1024) throw runtime_error("10-bit tile pos overflow");
                if (dir == 0) {
                    if (pos == prev_p0) continue;
                    prev_p0 = pos;
                } else {
                    if (pos == prev_p1) continue;
                    prev_p1 = pos;
                }
                V addr = (V(id) << 11) | (V(pos) << 1) | V(dir);
                post.push_back({anchor, addr});
            }
        }
        sort(post.begin(), post.end());
        post.erase(unique(post.begin(), post.end()), post.end());

        // Partition into light (<= heavy_thresh) and heavy (> heavy_thresh)
        heavy.clear();
        size_t dest = 0;
        for (size_t i = 0; i < post.size();) {
            size_t j = i + 1;
            V anchor = post[i].first;
            while (j < post.size() && post[j].first == anchor) ++j;
            if (j - i > heavy_thresh) {
                heavy.push_back(anchor);
            } else {
                for (size_t q = i; q < j; ++q) post[dest++] = post[q];
            }
            i = j;
        }
        post.resize(dest);

        // Heavy exact canonical full-kmer CSR table
        group_keys.clear(); group_starts.clear(); group_addresses.clear();
        if (post.size() > UINT32_MAX) throw runtime_error("light directory postings exceed 32-bit offsets");
        if (!heavy.empty()) {
            vector<pair<V, V>> direct;
            for (U id = 0; id < valid_starts.size(); ++id) {
                U n = valid_starts[id];
                for (U x = 0; x < n; ++x) {
                    V w = word_at(id, x);
                    V rw = rev64(w, seed_length);
                    U dir = (rw < w) ? 1u : 0u;
                    V cw = dir ? rw : w;
                    if (binary_search(heavy.begin(), heavy.end(), minimizer64(cw).first)) {
                        if (x >= 1024) throw runtime_error("10-bit heavy x overflow");
                        direct.push_back({cw, (V(id) << 11) | (V(x) << 1) | V(dir)});
                    }
                }
            }
            if (direct.size() > UINT32_MAX) throw runtime_error("heavy directory postings exceed 32-bit offsets");
            sort(direct.begin(), direct.end());
            group_keys.reserve(direct.size());
            group_starts.reserve(direct.size() + 1);
            group_addresses.reserve(direct.size());
            for (size_t i = 0; i < direct.size(); ++i) {
                if (i == 0 || direct[i].first != direct[i - 1].first) {
                    group_keys.push_back(direct[i].first);
                    group_starts.push_back(U(group_addresses.size()));
                }
                group_addresses.push_back(direct[i].second);
            }
            group_starts.push_back(U(group_addresses.size()));
        }

        // Compress light quotient directory (64-bit safe!)
        const U keybits = 2 * m_len;
        U prefix = 0;
        while (prefix < keybits && prefix < 26 && (V(16) << prefix) < post.size()) ++prefix;
        const size_t buckets = size_t(1) << prefix;
        const U low_bits = keybits - prefix;
        const V low_mask = (low_bits == 64) ? ~V(0) : ((V(1) << low_bits) - 1ULL);

        U largest_pos = 0;
        for (const auto& e : post) largest_pos = max(largest_pos, U((e.second >> 1) & 1023ULL));
        light_pos_bits = bits_for(largest_pos);
        V max_compact = 0;
        for (const auto& e : post) {
            V id = e.second >> 11;
            V pos = (e.second >> 1) & 1023ULL;
            V dir = e.second & 1ULL;
            V c = (id << (light_pos_bits + 1)) | (pos << 1) | dir;
            if (c > max_compact) max_compact = c;
        }
        U addr_bits = bits_for(max_compact);

        lows.allocate(post.size(), low_bits);
        addresses.allocate(post.size(), addr_bits);
        offsets.assign(buckets + 1, 0);
        native_addresses.resize(post.size());
        for (size_t i = 0; i < post.size(); ++i) {
            V key = post[i].first;
            ++offsets[(key >> low_bits) + 1];
            lows.set(i, key & low_mask);
            V id = post[i].second >> 11;
            V pos = (post[i].second >> 1) & 1023ULL;
            V dir = post[i].second & 1ULL;
            addresses.set(i, (id << (light_pos_bits + 1)) | (pos << 1) | dir);
            native_addresses[i] = post[i].second;
        }
        for (size_t i = 1; i < offsets.size(); ++i) offsets[i] += offsets[i - 1];
        vector<pair<V, V>>().swap(post);
    }

    size_t save(const string& path) const {
        if (offsets.size() < 2) throw runtime_error("cannot save empty/unbuilt IndexV2");
        if (!lows.words.empty() && addresses.words.empty())
            throw runtime_error("cannot save IndexV2 after load(..., decode_all=true) released packed arrays");
        ofstream f(path, ios::binary);
        f.exceptions(ios::badbit | ios::failbit);
        const U magic = 0x544C5633u; // "TLV3" (compact disk layout)
        put_val(f, magic);
        put_val(f, seed_length);
        put_val(f, window);
        put_val(f, rule);
        put_val(f, light_pos_bits);
        // Pack bases_begin as per-tile DNA lengths + valid_starts tightly
        put_val(f, V(valid_starts.size()));
        U max_vs = 0;
        for (U v : valid_starts) max_vs = max(max_vs, v);
        PackedWords64 vs_p;
        vs_p.allocate(valid_starts.size(), bits_for(max_vs));
        for (size_t i = 0; i < valid_starts.size(); ++i) vs_p.set(i, valid_starts[i]);
        vs_p.save(f);
        dump_vec(f, dna);
        // Pack origins_begin deltas (tile occurrence counts) + optional rc_split deltas
        U max_occ = 0;
        for (size_t i = 0; i < valid_starts.size(); ++i)
            max_occ = max(max_occ, origins_begin[i + 1] - origins_begin[i]);
        PackedWords64 occ_p;
        occ_p.allocate(valid_starts.size(), bits_for(max_occ));
        for (size_t i = 0; i < valid_starts.size(); ++i) occ_p.set(i, origins_begin[i + 1] - origins_begin[i]);
        occ_p.save(f);
        bool has_rc = false;
        for (size_t i = 0; i < valid_starts.size(); ++i) {
            if (origins_rc_split[i] != origins_begin[i + 1]) { has_rc = true; break; }
        }
        uint8_t rc_flag = has_rc ? 1 : 0;
        put_val(f, rc_flag);
        if (has_rc) {
            U max_fwd = 0;
            for (size_t i = 0; i < valid_starts.size(); ++i)
                max_fwd = max(max_fwd, origins_rc_split[i] - origins_begin[i]);
            PackedWords64 fwd_p;
            fwd_p.allocate(valid_starts.size(), bits_for(max_fwd));
            for (size_t i = 0; i < valid_starts.size(); ++i) fwd_p.set(i, origins_rc_split[i] - origins_begin[i]);
            fwd_p.save(f);
        }
        run_ids.save(f);
        positions.save(f);
        // Pack heavy anchors & exact groups tightly
        put_val(f, V(heavy.size()));
        if (!heavy.empty()) {
            const U m_len = seed_length + 1 - window;
            PackedWords64 hp; hp.allocate(heavy.size(), 2 * m_len);
            for (size_t i = 0; i < heavy.size(); ++i) hp.set(i, heavy[i]);
            hp.save(f);
        }
        put_val(f, V(group_keys.size()));
        if (!group_keys.empty()) {
            PackedWords64 gkp; gkp.allocate(group_keys.size(), 2 * seed_length);
            for (size_t i = 0; i < group_keys.size(); ++i) gkp.set(i, group_keys[i]);
            gkp.save(f);
            U max_gs = 0;
            for (size_t i = 0; i < group_keys.size(); ++i)
                max_gs = max(max_gs, group_starts[i + 1] - group_starts[i]);
            PackedWords64 gsp; gsp.allocate(group_keys.size(), bits_for(max_gs));
            for (size_t i = 0; i < group_keys.size(); ++i) gsp.set(i, group_starts[i + 1] - group_starts[i]);
            gsp.save(f);
            put_val(f, V(group_addresses.size()));
            V max_ga = 0;
            for (V a : group_addresses) max_ga = max(max_ga, a);
            PackedWords64 gap; gap.allocate(group_addresses.size(), bits_for(max_ga));
            for (size_t i = 0; i < group_addresses.size(); ++i) gap.set(i, group_addresses[i]);
            gap.save(f);
        }
        // Pack bucket counts tightly
        U max_cnt = 0;
        for (size_t i = 1; i < offsets.size(); ++i) max_cnt = max(max_cnt, offsets[i] - offsets[i - 1]);
        PackedWords64 cnts;
        cnts.allocate(offsets.size() - 1, bits_for(max_cnt));
        for (size_t i = 1; i < offsets.size(); ++i) cnts.set(i - 1, offsets[i] - offsets[i - 1]);
        put_val(f, V(offsets.size() - 1));
        cnts.save(f);
        lows.save(f);
        addresses.save(f);
        return size_t(f.tellp());
    }

    void load(const string& path, bool decode_all = true) {
        decoded_mode = decode_all;
        inline_flanks_w4 = false;
        native_addresses.clear();
        origins.clear();
        ifstream f(path, ios::binary);
        f.exceptions(ios::badbit | ios::failbit);
        U magic = 0; get_val(f, magic);
        if (magic != 0x544C5633u) throw runtime_error("invalid TLV3 index magic");
        get_val(f, seed_length);
        get_val(f, window);
        get_val(f, rule);
        get_val(f, light_pos_bits);
        if ((seed_length & 1u) == 0 || seed_length < 11 || seed_length > 31) throw runtime_error("invalid TLV3 seed_length");
        if (window < 1 || window >= seed_length) throw runtime_error("invalid TLV3 window");
        if (light_pos_bits > 10) throw runtime_error("invalid TLV3 light_pos_bits");
        V nt = 0; get_val(f, nt);
        PackedWords64 vs_p; vs_p.load(f);
        valid_starts.resize(size_t(nt));
        bases_begin.resize(size_t(nt));
        V tb = 0;
        for (size_t i = 0; i < size_t(nt); ++i) {
            U vs = U(vs_p.at(i));
            valid_starts[i] = vs;
            bases_begin[i] = tb;
            tb += (vs == 0) ? 0ULL : (V(vs) + seed_length - 1ULL);
        }
        take_vec(f, dna);
        PackedWords64 occ_p; occ_p.load(f);
        origins_begin.assign(size_t(nt) + 1, 0);
        for (size_t i = 0; i < size_t(nt); ++i) origins_begin[i + 1] = origins_begin[i] + U(occ_p.at(i));
        uint8_t rc_flag = 0; get_val(f, rc_flag);
        origins_rc_split.resize(size_t(nt));
        if (rc_flag) {
            PackedWords64 fwd_p; fwd_p.load(f);
            for (size_t i = 0; i < size_t(nt); ++i) origins_rc_split[i] = origins_begin[i] + U(fwd_p.at(i));
        } else {
            for (size_t i = 0; i < size_t(nt); ++i) origins_rc_split[i] = origins_begin[i + 1];
        }
        run_ids.load(f);
        positions.load(f);
        V nh = 0; get_val(f, nh);
        heavy.resize(size_t(nh));
        if (nh) {
            PackedWords64 hp; hp.load(f);
            for (size_t i = 0; i < size_t(nh); ++i) heavy[i] = hp.at(i);
        }
        V ng = 0; get_val(f, ng);
        group_keys.resize(size_t(ng));
        group_starts.clear(); group_addresses.clear();
        if (ng) {
            PackedWords64 gkp; gkp.load(f);
            for (size_t i = 0; i < size_t(ng); ++i) group_keys[i] = gkp.at(i);
            PackedWords64 gsp; gsp.load(f);
            group_starts.assign(size_t(ng) + 1, 0);
            for (size_t i = 0; i < size_t(ng); ++i) group_starts[i + 1] = group_starts[i] + U(gsp.at(i));
            V nga = 0; get_val(f, nga);
            PackedWords64 gap; gap.load(f);
            group_addresses.resize(size_t(nga));
            for (size_t i = 0; i < size_t(nga); ++i) group_addresses[i] = gap.at(i);
        }
        V n_buckets = 0; get_val(f, n_buckets);
        PackedWords64 cnts; cnts.load(f);
        offsets.assign(size_t(n_buckets) + 1, 0);
        for (size_t i = 0; i < size_t(n_buckets); ++i) offsets[i + 1] = offsets[i] + U(cnts.at(i));
        lows.load(f);
        addresses.load(f);
        if (decode_all) {
            native_addresses.resize(offsets.back());
            const V pos_mask = (V(1) << light_pos_bits) - 1ULL;
            for (size_t i = 0; i < native_addresses.size(); ++i) {
                V a = addresses.at(i);
                V dir = a & 1ULL;
                V pos = (a >> 1) & pos_mask;
                V id = a >> (light_pos_bits + 1);
                native_addresses[i] = (id << 11) | (pos << 1) | dir;
            }
            vector<V>().swap(addresses.words);
            origins.resize(origins_begin.back());
            for (size_t j = 0; j < origins.size(); ++j) {
                origins[j] = {U(run_ids.at(j)), U(positions.at(j))};
            }
            vector<V>().swap(run_ids.words);
            vector<V>().swap(positions.words);
            pack_inline_flanks_w4();
        }
    }

    inline array<U, 2> origin_at(U j) const {
        if (decoded_mode) return origins[j];
        return {U(run_ids.at(j)), U(positions.at(j))};
    }

    // Branchless split-origin projection (ZERO per-origin branch/shift!)
    inline void project(U id, U x, U strand, vector<Hit>& out) const {
        U b0 = origins_begin[id], sp = origins_rc_split[id], b1 = origins_begin[id + 1];
        if (decoded_mode) {
            for (U j = b0; j < sp; ++j) {
                auto o = origins[j];
                out.push_back({o[0], o[1] + x, strand});
            }
            if (sp < b1) {
                U rx = valid_starts[id] - 1u - x;
                U rstrand = strand ^ 1u;
                for (U j = sp; j < b1; ++j) {
                    auto o = origins[j];
                    out.push_back({o[0], o[1] + rx, rstrand});
                }
            }
        } else {
            for (U j = b0; j < sp; ++j) {
                out.push_back({U(run_ids.at(j)), U(positions.at(j)) + x, strand});
            }
            if (sp < b1) {
                U rx = valid_starts[id] - 1u - x;
                U rstrand = strand ^ 1u;
                for (U j = sp; j < b1; ++j) {
                    out.push_back({U(run_ids.at(j)), U(positions.at(j)) + rx, rstrand});
                }
            }
        }
    }

    // SINGLE-LOOKUP CANONICAL LOCATE (replaces 2 separate lookups with 1!)
    inline void find_both(V q, vector<Hit>& out) const {
        V rq = rev64(q, seed_length);
        U q_rev = (rq < q) ? 1u : 0u;
        V cq = q_rev ? rq : q;
        V rcq = q_rev ? q : rq;
        auto [anchor, phase] = minimizer64(cq);
        if (!heavy.empty() && binary_search(heavy.begin(), heavy.end(), anchor)) {
            auto it = lower_bound(group_keys.begin(), group_keys.end(), cq);
            if (it == group_keys.end() || *it != cq) return;
            size_t g = size_t(it - group_keys.begin());
            for (U i = group_starts[g]; i < group_starts[g + 1]; ++i) {
                V a = group_addresses[i];
                U id = U(a >> 11), x = U((a >> 1) & 1023ULL), dir = U(a & 1ULL);
                project(id, x, q_rev ^ dir, out);
            }
            return;
        }
        const U m_len = seed_length + 1 - window;
        const U rev_shift = seed_length - m_len - phase;
        const U lw = lows.width;
        const V lmask = (lw == 64) ? ~V(0) : ((V(1) << lw) - 1ULL);
        size_t bucket = size_t(anchor >> lw);
        V desired = anchor & lmask;
        U lo = offsets[bucket], end = offsets[bucket + 1], hi = end;
        while (lo < hi) {
            U mid = lo + ((hi - lo) >> 1);
            if (lows.at(mid) < desired) lo = mid + 1;
            else hi = mid;
        }
        if (inline_flanks_w4) {
            auto pack_l = [](V w, U n, U off_hi) -> V { V r = 0; for (U i = 0; i < n; ++i) r |= ((w >> (2 * (off_hi + i))) & 3ULL) << (2 * i); return r; };
            auto pack_r = [](V w, U n) -> V { V r = 0; for (U i = 0; i < n; ++i) r |= ((w >> (2 * (n - 1 - i))) & 3ULL) << (2 * i); return r; };
            const U l0 = phase, r0 = 3u - phase, l1 = rev_shift, r1 = 3u - rev_shift;
            const V lm0 = (1ULL << (2 * l0)) - 1ULL, rm0 = (1ULL << (2 * r0)) - 1ULL;
            const V lv0 = pack_l(cq, l0, m_len + r0), rv0 = pack_r(cq, r0);
            const V lm1 = (1ULL << (2 * l1)) - 1ULL, rm1 = (1ULL << (2 * r1)) - 1ULL;
            const V lv1 = pack_l(rcq, l1, m_len + r1), rv1 = pack_r(rcq, r1);
            while (lo < end && lows.at(lo) == desired) {
                V a = native_addresses[lo++];
                U dir = U(a & 1ULL), la = U((a >> 55) & 3ULL), ra = U((a >> 57) & 3ULL);
                V lb = (a >> 43) & 63ULL, rb = (a >> 49) & 63ULL;
                if (dir == 0) { if (la < l0 || ra < r0 || (lb & lm0) != lv0 || (rb & rm0) != rv0) continue; }
                else { if (la < l1 || ra < r1 || (lb & lm1) != lv1 || (rb & rm1) != rv1) continue; }
                U id = U(a >> 11), pos = U((a >> 1) & 1023ULL);
                project(id, pos - (dir ? rev_shift : phase), q_rev ^ dir, out);
            }
            return;
        }
        const V pos_mask = (V(1) << light_pos_bits) - 1ULL;
        while (lo < end && lows.at(lo) == desired) {
            U id, pos, dir;
            if (decoded_mode) {
                V a = native_addresses[lo++];
                id = U(a >> 11); pos = U((a >> 1) & 1023ULL); dir = U(a & 1ULL);
            } else {
                V a = addresses.at(lo++);
                dir = U(a & 1ULL); pos = U((a >> 1) & pos_mask); id = U(a >> (light_pos_bits + 1));
            }
            U sh = dir ? rev_shift : phase;
            if (pos < sh) continue;
            U x = pos - sh;
            if (x >= valid_starts[id]) continue;
            if (word_at(id, x) != (dir ? rcq : cq)) continue;
            project(id, x, q_rev ^ dir, out);
        }
    }

    // SINGLE-LOOKUP CANONICAL COUNT (both strands in 1 lookup!)
    inline V count_both(V q) const {
        V rq = rev64(q, seed_length);
        U q_rev = (rq < q) ? 1u : 0u;
        V cq = q_rev ? rq : q;
        V rcq = q_rev ? q : rq;
        auto [anchor, phase] = minimizer64(cq);
        V total = 0;
        if (!heavy.empty() && binary_search(heavy.begin(), heavy.end(), anchor)) {
            auto it = lower_bound(group_keys.begin(), group_keys.end(), cq);
            if (it == group_keys.end() || *it != cq) return 0;
            size_t g = size_t(it - group_keys.begin());
            for (U i = group_starts[g]; i < group_starts[g + 1]; ++i) {
                U id = U(group_addresses[i] >> 11);
                total += origins_begin[id + 1] - origins_begin[id];
            }
            return total;
        }
        const U m_len = seed_length + 1 - window;
        const U rev_shift = seed_length - m_len - phase;
        const U lw = lows.width;
        const V lmask = (lw == 64) ? ~V(0) : ((V(1) << lw) - 1ULL);
        size_t bucket = size_t(anchor >> lw);
        V desired = anchor & lmask;
        U lo = offsets[bucket], end = offsets[bucket + 1], hi = end;
        while (lo < hi) {
            U mid = lo + ((hi - lo) >> 1);
            if (lows.at(mid) < desired) lo = mid + 1;
            else hi = mid;
        }
        if (inline_flanks_w4) {
            auto pack_l = [](V w, U n, U off_hi) -> V { V r = 0; for (U i = 0; i < n; ++i) r |= ((w >> (2 * (off_hi + i))) & 3ULL) << (2 * i); return r; };
            auto pack_r = [](V w, U n) -> V { V r = 0; for (U i = 0; i < n; ++i) r |= ((w >> (2 * (n - 1 - i))) & 3ULL) << (2 * i); return r; };
            const U l0 = phase, r0 = 3u - phase, l1 = rev_shift, r1 = 3u - rev_shift;
            const V lm0 = (1ULL << (2 * l0)) - 1ULL, rm0 = (1ULL << (2 * r0)) - 1ULL;
            const V lv0 = pack_l(cq, l0, m_len + r0), rv0 = pack_r(cq, r0);
            const V lm1 = (1ULL << (2 * l1)) - 1ULL, rm1 = (1ULL << (2 * r1)) - 1ULL;
            const V lv1 = pack_l(rcq, l1, m_len + r1), rv1 = pack_r(rcq, r1);
            while (lo < end && lows.at(lo) == desired) {
                V a = native_addresses[lo++];
                U dir = U(a & 1ULL), la = U((a >> 55) & 3ULL), ra = U((a >> 57) & 3ULL);
                V lb = (a >> 43) & 63ULL, rb = (a >> 49) & 63ULL;
                if (dir == 0) { if (la < l0 || ra < r0 || (lb & lm0) != lv0 || (rb & rm0) != rv0) continue; }
                else { if (la < l1 || ra < r1 || (lb & lm1) != lv1 || (rb & rm1) != rv1) continue; }
                U id = U(a >> 11);
                total += origins_begin[id + 1] - origins_begin[id];
            }
            return total;
        }
        const V pos_mask = (V(1) << light_pos_bits) - 1ULL;
        while (lo < end && lows.at(lo) == desired) {
            U id, pos, dir;
            if (decoded_mode) {
                V a = native_addresses[lo++];
                id = U(a >> 11); pos = U((a >> 1) & 1023ULL); dir = U(a & 1ULL);
            } else {
                V a = addresses.at(lo++);
                dir = U(a & 1ULL); pos = U((a >> 1) & pos_mask); id = U(a >> (light_pos_bits + 1));
            }
            U sh = dir ? rev_shift : phase;
            if (pos < sh) continue;
            U x = pos - sh;
            if (x >= valid_starts[id]) continue;
            if (word_at(id, x) != (dir ? rcq : cq)) continue;
            total += origins_begin[id + 1] - origins_begin[id];
        }
        return total;
    }

    // SINGLE-LOOKUP CANONICAL TILE-SPACE HIT COLLECTION (for Algorithm 1 Deferred Voting!)
    inline void find_tiles_both(V q, int32_t read_pos, vector<TileHit>& out) const {
        V rq = rev64(q, seed_length);
        U q_rev = (rq < q) ? 1u : 0u;
        V cq = q_rev ? rq : q;
        V rcq = q_rev ? q : rq;
        auto [anchor, phase] = minimizer64(cq);
        if (!heavy.empty() && binary_search(heavy.begin(), heavy.end(), anchor)) {
            auto it = lower_bound(group_keys.begin(), group_keys.end(), cq);
            if (it == group_keys.end() || *it != cq) return;
            size_t g = size_t(it - group_keys.begin());
            for (U i = group_starts[g]; i < group_starts[g + 1]; ++i) {
                V a = group_addresses[i];
                U id = U(a >> 11), x = U((a >> 1) & 1023ULL), dir = U(a & 1ULL);
                U st = q_rev ^ dir;
                int64_t td = (st == 0) ? (int64_t(x) - int64_t(read_pos)) : (int64_t(x) + int64_t(read_pos));
                out.push_back({id, td, st});
            }
            return;
        }
        const U m_len = seed_length + 1 - window;
        const U rev_shift = seed_length - m_len - phase;
        const U lw = lows.width;
        const V lmask = (lw == 64) ? ~V(0) : ((V(1) << lw) - 1ULL);
        size_t bucket = size_t(anchor >> lw);
        V desired = anchor & lmask;
        U lo = offsets[bucket], end = offsets[bucket + 1], hi = end;
        while (lo < hi) {
            U mid = lo + ((hi - lo) >> 1);
            if (lows.at(mid) < desired) lo = mid + 1;
            else hi = mid;
        }
        if (inline_flanks_w4) {
            auto pack_l = [](V w, U n, U off_hi) -> V { V r = 0; for (U i = 0; i < n; ++i) r |= ((w >> (2 * (off_hi + i))) & 3ULL) << (2 * i); return r; };
            auto pack_r = [](V w, U n) -> V { V r = 0; for (U i = 0; i < n; ++i) r |= ((w >> (2 * (n - 1 - i))) & 3ULL) << (2 * i); return r; };
            const U l0 = phase, r0 = 3u - phase, l1 = rev_shift, r1 = 3u - rev_shift;
            const V lm0 = (1ULL << (2 * l0)) - 1ULL, rm0 = (1ULL << (2 * r0)) - 1ULL;
            const V lv0 = pack_l(cq, l0, m_len + r0), rv0 = pack_r(cq, r0);
            const V lm1 = (1ULL << (2 * l1)) - 1ULL, rm1 = (1ULL << (2 * r1)) - 1ULL;
            const V lv1 = pack_l(rcq, l1, m_len + r1), rv1 = pack_r(rcq, r1);
            while (lo < end && lows.at(lo) == desired) {
                V a = native_addresses[lo++];
                U dir = U(a & 1ULL), la = U((a >> 55) & 3ULL), ra = U((a >> 57) & 3ULL);
                V lb = (a >> 43) & 63ULL, rb = (a >> 49) & 63ULL;
                if (dir == 0) { if (la < l0 || ra < r0 || (lb & lm0) != lv0 || (rb & rm0) != rv0) continue; }
                else { if (la < l1 || ra < r1 || (lb & lm1) != lv1 || (rb & rm1) != rv1) continue; }
                U id = U(a >> 11), pos = U((a >> 1) & 1023ULL), x = pos - (dir ? rev_shift : phase);
                U st = q_rev ^ dir;
                int64_t td = (st == 0) ? (int64_t(x) - int64_t(read_pos)) : (int64_t(x) + int64_t(read_pos));
                out.push_back({id, td, st});
            }
            return;
        }
        const V pos_mask = (V(1) << light_pos_bits) - 1ULL;
        while (lo < end && lows.at(lo) == desired) {
            U id, pos, dir;
            if (decoded_mode) {
                V a = native_addresses[lo++];
                id = U(a >> 11); pos = U((a >> 1) & 1023ULL); dir = U(a & 1ULL);
            } else {
                V a = addresses.at(lo++);
                dir = U(a & 1ULL); pos = U((a >> 1) & pos_mask); id = U(a >> (light_pos_bits + 1));
            }
            U sh = dir ? rev_shift : phase;
            if (pos < sh) continue;
            U x = pos - sh;
            if (x >= valid_starts[id]) continue;
            if (word_at(id, x) != (dir ? rcq : cq)) continue;
            U st = q_rev ^ dir;
            int64_t td = (st == 0) ? (int64_t(x) - int64_t(read_pos)) : (int64_t(x) + int64_t(read_pos));
            out.push_back({id, td, st});
        }
    }
};

} // namespace tessv2
