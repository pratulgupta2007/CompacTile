// Clean standalone C++20 prototype & exactness verifier for
// Canonical Center-Owned Local-Minimum Tiling (CLMT) vs Forward Stateful CDC.
#include <algorithm>
#include <array>
#include <cstdint>
#include <deque>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <vector>

using namespace std;
using U = uint32_t;
using V = uint64_t;

static inline U base4(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: throw runtime_error("non-ACGT base in test_clmt");
    }
}

static inline char comp_char(char c) {
    switch (c) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        default: return 'N';
    }
}

static inline string revcomp_str(string_view s) {
    string r(s.size(), 'A');
    for (size_t i = 0; i < s.size(); ++i) r[i] = comp_char(s[s.size() - 1 - i]);
    return r;
}

static inline U mix32(U x) {
    x ^= x >> 16;
    x *= 0x7feb352dU;
    x ^= x >> 15;
    x *= 0x846ca68bU;
    return x ^ (x >> 16);
}

static inline U revcomp_word(U w, U len) {
    U r = 0;
    for (U i = 0; i < len; ++i) {
        r = (r << 2) | (3U ^ (w & 3U));
        w >>= 2;
    }
    return r;
}

// Symmetric midpoint split for spans > M (100% reverse-complement invariant even on odd lengths)
static void split_long_span(string_view s, U a, U b, U M, vector<U>& out) {
    if (b - a <= M) return;
    U len = b - a;
    U mid;
    if ((len & 1U) == 0) {
        mid = a + (len >> 1);
    } else {
        // Odd-length DNA string can NEVER equal its own reverse complement (middle base != comp)
        string_view sub = s.substr(a, len);
        bool fwd_smaller = false;
        for (U i = 0; i < len; ++i) {
            U f = base4(sub[i]);
            U rc = 3U ^ base4(sub[len - 1 - i]);
            if (f != rc) { fwd_smaller = (f < rc); break; }
        }
        mid = fwd_smaller ? (a + (len >> 1)) : (a + (len >> 1) + 1);
    }
    split_long_span(s, a, mid, M, out);
    out.push_back(mid);
    split_long_span(s, mid, b, M, out);
}

// Compute inter-base gap cuts in [h, N - h] using strict radius-r local minima of canonical even-s hashes
static vector<U> clmt_cuts(string_view s, U k, U s_len = 16, U r = 23, U M = 256) {
    if (M < 2) throw runtime_error("clmt M must be >= 2");
    if (s.size() < k) return {};
    U N = U(s.size());
    U h = (k - 1) / 2;
    U sh = s_len / 2;
    vector<U> cuts;
    cuts.push_back(h);
    if (N >= s_len) {
        U num_gaps = N - s_len + 1; // gap g corresponds to inter-base position i = g + sh, covering s[g .. g + s_len - 1]
        vector<U> hashes(num_gaps);
        U fw = 0, rc = 0;
        const U shift_top = 2 * (s_len - 1);
        const U fw_mask = (s_len == 16) ? ~U(0) : ((U(1) << (2 * s_len)) - 1u);
        for (U idx = 0; idx < N; ++idx) {
            U b = base4(s[idx]);
            fw = ((fw << 2) | b) & fw_mask;
            rc = (rc >> 2) | ((3U ^ b) << shift_top);
            if (idx + 1 >= s_len) {
                U g = idx + 1 - s_len;
                hashes[g] = mix32(min(fw, rc));
            }
        }
        // Strict local minimum over symmetric radius r: gap g in [r, num_gaps - 1 - r]
        // Use O(N) sliding window monotonic queue (strictly minimal iff minimum AND unique in [g-r, g+r])
        if (num_gaps > 2 * r) {
            U W = 2 * r + 1;
            deque<U> dq;
            // Track both min value and count of min value in window [left, right]
            // Simpler & exact: store indices with non-decreasing hashes; at window end (right = g + r),
            // g is strict local minimum iff dq.front() == g AND (dq.size() == 1 || hashes[dq[1]] > hashes[g])
            // Wait: a non-decreasing deque keeps equal elements too if we pop only while hashes[back] > hashes[right]!
            for (U right = 0; right < num_gaps; ++right) {
                while (!dq.empty() && hashes[dq.back()] > hashes[right]) dq.pop_back();
                dq.push_back(right);
                if (right + 1 >= W) {
                    U left = right + 1 - W;
                    while (dq.front() < left) dq.pop_front();
                    U center = left + r;
                    if (dq.front() == center && (dq.size() == 1 || hashes[dq[1]] > hashes[center])) {
                        U gap_pos = center + sh;
                        if (gap_pos > h && gap_pos < N - h) {
                            cuts.push_back(gap_pos);
                        }
                    }
                }
            }
        }
    }
    cuts.push_back(N - h);
    // Apply symmetric midpoint split if any gap > M
    vector<U> final_cuts;
    final_cuts.push_back(cuts[0]);
    for (size_t i = 0; i + 1 < cuts.size(); ++i) {
        split_long_span(s, cuts[i], cuts[i + 1], M, final_cuts);
        final_cuts.push_back(cuts[i + 1]);
    }
    return final_cuts;
}

// Forward stateful CDC cuts (baseline)
static vector<U> forward_cdc_cuts(string_view s, U m = 32, U p = 16, U M = 256) {
    vector<U> cuts = {0};
    U start = 0, kreg = 0;
    for (U end = 1; end <= s.size(); ++end) {
        kreg = ((kreg << 2) | base4(s[end - 1])) & 0x3fffffffU;
        U n = end - start;
        if (end == s.size() || n == M || (n >= m && (mix32(kreg) % p) == 0)) {
            cuts.push_back(end);
            start = end;
        }
    }
    return cuts;
}

struct PackedWords {
    V count = 0;
    U width = 0;
    vector<V> data;
    void allocate(V n, U w) { count = n; width = w; data.assign((n * w + 63) / 64 + 1, 0); }
    void set(V i, U val) {
        if (!width) return;
        V bit = i * width, word = bit >> 6, off = bit & 63;
        data[word] |= V(val) << off;
        if (off + width > 64) data[word + 1] |= V(val) >> (64 - off);
    }
    U at(V i) const {
        if (!width) return 0;
        V bit = i * width, word = bit >> 6, off = bit & 63;
        V raw = data[word] >> off;
        if (off + width > 64) raw |= data[word + 1] << (64 - off);
        return U(raw & ((V(1) << width) - 1));
    }
    size_t bytes() const { return 12 + data.size() * 8; }
};

static U bit_width(U v) { U n = 0; while (v) { ++n; v >>= 1; } return n; }

struct IndexStats {
    size_t distinct_tiles = 0;
    size_t total_origins = 0;
    size_t heavy_anchors = 0;
    size_t dna_bytes = 0;
    size_t origins_bytes = 0;
    size_t light_bytes = 0;
    size_t heavy_bytes = 0;
    size_t total_bytes = 0;
    double mean_tile_len = 0.0;
};

struct ClmtIndex {
    U k = 15, W = 4, s_len = 16, r = 23, M = 256;
    bool mode_clmt = true; // true = CLMT, false = forward CDC (or regular if reg_w > 0)
    U reg_w = 0;

    vector<string> tile_seqs;
    vector<U> valid_starts;
    vector<vector<array<U, 3>>> tile_occ; // {run_id, tile_start_off, is_rc}

    vector<U> heavy;
    vector<U> group_keys, group_starts, group_addresses;
    vector<V> direct;
    vector<U> offsets;
    PackedWords lows, addresses;
    U light_pos_bits = 10;

    U word_at(U tid, U x) const {
        U w = 0;
        const string& s = tile_seqs[tid];
        for (U i = 0; i < k; ++i) w = (w << 2) | base4(s[x + i]);
        return w;
    }

    pair<U, U> minimizer(U full) const {
        U shift = 2 * (k + 1 - W), mask = (1U << shift) - 1;
        U phase = 0;
        U anchor = (full >> (2 * (W - 1))) & mask;
        U best = mix32(anchor);
        for (U i = 1; i < W; ++i) {
            U part = (full >> (2 * (W - 1 - i))) & mask;
            U sc = mix32(part);
            if (sc < best) { best = sc; anchor = part; phase = i; }
        }
        return {anchor, phase};
    }

    IndexStats build(const vector<string>& runs) {
        U h = (k - 1) / 2;
        unordered_map<string, U> ids;
        size_t total_owned_bases = 0;
        for (U rid = 0; rid < runs.size(); ++rid) {
            const string& s = runs[rid];
            if (s.size() < k) continue;
            if (mode_clmt) {
                auto cuts = clmt_cuts(s, k, s_len, r, M);
                for (size_t i = 0; i + 1 < cuts.size(); ++i) {
                    U ca = cuts[i], cb = cuts[i + 1];
                    U n = cb - ca;
                    total_owned_bases += n;
                    U ext_start = ca - h;
                    U ext_len = n + k - 1;
                    string sub = s.substr(ext_start, ext_len);
                    string rc = revcomp_str(sub);
                    U is_rc = (rc < sub) ? 1U : 0U;
                    string key = is_rc ? move(rc) : move(sub);
                    auto [it, added] = ids.try_emplace(key, U(tile_seqs.size()));
                    if (added) {
                        tile_seqs.push_back(it->first);
                        valid_starts.push_back(n);
                        tile_occ.emplace_back();
                    }
                    tile_occ[it->second].push_back({rid, ext_start, is_rc});
                }
            } else {
                vector<U> cuts;
                if (reg_w > 0) {
                    cuts.push_back(0);
                    for (U e = reg_w; e < s.size(); e += reg_w) cuts.push_back(e);
                    cuts.push_back(U(s.size()));
                } else {
                    cuts = forward_cdc_cuts(s);
                }
                for (size_t i = 0; i + 1 < cuts.size(); ++i) {
                    U ca = cuts[i], cb = cuts[i + 1];
                    U n = cb - ca;
                    total_owned_bases += n;
                    U ext_len = min(n + k - 1, U(s.size()) - ca);
                    U v = (ext_len >= k) ? (ext_len - k + 1) : 0;
                    if (v == 0) continue;
                    string key;
                    key.reserve(4 + ext_len);
                    key.append(reinterpret_cast<const char*>(&n), 4);
                    key.append(s, ca, ext_len);
                    auto [it, added] = ids.try_emplace(key, U(tile_seqs.size()));
                    if (added) {
                        tile_seqs.push_back(s.substr(ca, ext_len));
                        valid_starts.push_back(v);
                        tile_occ.emplace_back();
                    }
                    tile_occ[it->second].push_back({rid, ca, 0U});
                }
            }
        }
        ids.clear();

        // Build Layer 2 (identical skewed minimizer index as TessLocate index.inc)
        if (tile_seqs.size() >= (1u << 22)) throw runtime_error("prototype tile count >= 2^22");
        vector<V> post;
        for (U tid = 0; tid < tile_seqs.size(); ++tid) {
            U previous = UINT32_MAX;
            for (U x = 0; x < valid_starts[tid]; ++x) {
                auto [key, phase] = minimizer(word_at(tid, x));
                U pos = x + phase;
                if (pos >= 1024) throw runtime_error("10-bit pos overflow");
                if (pos != previous) post.push_back((V(key) << 32) | (tid << 10) | pos);
                previous = pos;
            }
        }
        sort(post.begin(), post.end());
        size_t dest = 0;
        for (size_t i = 0; i < post.size();) {
            size_t end = i + 1;
            U anchor = U(post[i] >> 32);
            while (end < post.size() && U(post[end] >> 32) == anchor) ++end;
            if (end - i > 64) heavy.push_back(anchor);
            else for (size_t j = i; j < end; ++j) post[dest++] = post[j];
            i = end;
        }
        post.resize(dest);

        for (U tid = 0; tid < tile_seqs.size(); ++tid) {
            for (U x = 0; x < valid_starts[tid]; ++x) {
                U full = word_at(tid, x);
                if (binary_search(heavy.begin(), heavy.end(), minimizer(full).first)) {
                    direct.push_back((V(full) << 32) | (tid << 10) | x);
                }
            }
        }
        sort(direct.begin(), direct.end());

        // CSR heavy grouping (matching index.inc)
        size_t heavy_bytes = 8 + heavy.size() * 4;
        if (!direct.empty()) {
            size_t groups = 1;
            for (size_t i = 1; i < direct.size(); ++i) groups += (direct[i] >> 32) != (direct[i - 1] >> 32);
            size_t csr_b = 24 + 4 * (2 * groups + 1 + direct.size());
            size_t flat_b = 8 + 8 * direct.size();
            if (csr_b < flat_b) {
                group_keys.reserve(groups);
                group_starts.reserve(groups + 1);
                group_addresses.reserve(direct.size());
                for (size_t i = 0; i < direct.size();) {
                    U fk = U(direct[i] >> 32);
                    group_keys.push_back(fk);
                    group_starts.push_back(U(group_addresses.size()));
                    while (i < direct.size() && U(direct[i] >> 32) == fk) group_addresses.push_back(U(direct[i++]));
                }
                group_starts.push_back(U(group_addresses.size()));
                direct.clear();
                heavy_bytes += csr_b;
            } else {
                heavy_bytes += flat_b;
            }
        } else {
            heavy_bytes += 8;
        }

        // Light quotienting (matching index.inc)
        U anchor_bits = 2 * (k + 1 - W);
        U prefix_bits = 0;
        while (prefix_bits < anchor_bits && (post.size() > (size_t(16) << prefix_bits))) ++prefix_bits;
        U low_bits = anchor_bits - prefix_bits;
        offsets.assign((size_t(1) << prefix_bits) + 1, 0);
        for (V entry : post) ++offsets[(U(entry >> 32) >> low_bits) + 1];
        for (size_t i = 1; i < offsets.size(); ++i) offsets[i] += offsets[i - 1];
        U max_pos = 0;
        for (V entry : post) max_pos = max(max_pos, U(entry) & 1023U);
        light_pos_bits = max(1U, bit_width(max_pos));
        lows.allocate(post.size(), low_bits);
        U addr_bits = bit_width(U(tile_seqs.size() ? tile_seqs.size() - 1 : 0)) + light_pos_bits;
        addresses.allocate(post.size(), addr_bits);
        for (size_t i = 0; i < post.size(); ++i) {
            lows.set(i, U(post[i] >> 32) & ((1U << low_bits) - 1));
            U tid = U(post[i]) >> 10, pos = U(post[i]) & 1023U;
            addresses.set(i, (tid << light_pos_bits) | pos);
        }

        // Compute exact serialized byte size matching index.inc
        size_t total_dna_bases = 0, total_orig = 0;
        U max_rid = 0, max_off = 0;
        for (U tid = 0; tid < tile_seqs.size(); ++tid) {
            total_dna_bases += tile_seqs[tid].size();
            total_orig += tile_occ[tid].size();
            for (auto& o : tile_occ[tid]) {
                max_rid = max(max_rid, o[0]);
                max_off = max(max_off, o[1]);
            }
        }
        size_t dna_words = (total_dna_bases + 31) / 32;
        size_t dna_b = 3 * (8 + (tile_seqs.size() + 1) * 4) + (8 + dna_words * 8);
        // Origins: run_ids + positions (+ 1 is_rc bit folded into positions when mode_clmt!)
        U rid_w = bit_width(max_rid);
        U off_w = bit_width(mode_clmt ? ((max_off << 1) | 1U) : max_off);
        size_t orig_b = (12 + 8 * ((total_orig * rid_w + 63) / 64 + 1))
                      + (12 + 8 * ((total_orig * off_w + 63) / 64 + 1));

        U max_bkt = 0;
        for (size_t i = 1; i < offsets.size(); ++i) max_bkt = max(max_bkt, offsets[i] - offsets[i - 1]);
        size_t dir_unpacked = 8 + offsets.size() * 4;
        size_t dir_packed = 12 + 8 * (((offsets.size() - 1) * bit_width(max_bkt) + 63) / 64 + 1);
        size_t light_b = min(dir_unpacked, dir_packed) + lows.bytes() + addresses.bytes();

        IndexStats st;
        st.distinct_tiles = tile_seqs.size();
        st.total_origins = total_orig;
        st.heavy_anchors = heavy.size();
        st.dna_bytes = dna_b;
        st.origins_bytes = orig_b;
        st.light_bytes = light_b;
        st.heavy_bytes = heavy_bytes;
        st.total_bytes = 24 + dna_b + orig_b + heavy_bytes + light_b;
        st.mean_tile_len = total_orig ? double(total_owned_bases) / double(total_orig) : 0.0;
        return st;
    }

    // Exact two-strand Locate returning sorted (run_id, offset, strand)
    vector<array<U, 3>> locate(U q_fwd) const {
        vector<array<U, 3>> out;
        auto emit_tile = [&](U tid, U x, U s_q) {
            U vt = valid_starts[tid];
            for (const auto& o : tile_occ[tid]) {
                if (!mode_clmt || o[2] == 0) {
                    out.push_back({o[0], o[1] + x, s_q});
                } else {
                    out.push_back({o[0], o[1] + (vt - 1 - x), s_q ^ 1U});
                }
            }
        };
        auto find_one = [&](U full, U s_q) {
            auto [anchor, phase] = minimizer(full);
            if (binary_search(heavy.begin(), heavy.end(), anchor)) {
                if (!group_keys.empty()) {
                    auto it = lower_bound(group_keys.begin(), group_keys.end(), full);
                    if (it == group_keys.end() || *it != full) return;
                    size_t g = size_t(it - group_keys.begin());
                    for (U i = group_starts[g]; i < group_starts[g + 1]; ++i)
                        emit_tile(group_addresses[i] >> 10, group_addresses[i] & 1023U, s_q);
                } else {
                    for (auto it = lower_bound(direct.begin(), direct.end(), V(full) << 32);
                         it != direct.end() && U(*it >> 32) == full; ++it)
                        emit_tile(U(*it) >> 10, U(*it) & 1023U, s_q);
                }
            } else {
                U bucket = anchor >> lows.width;
                U desired = anchor & ((1U << lows.width) - 1);
                U lo = offsets[bucket], end = offsets[bucket + 1], hi = end;
                while (lo < hi) { U mid = lo + (hi - lo) / 2; if (lows.at(mid) < desired) lo = mid + 1; else hi = mid; }
                while (lo < end && lows.at(lo) == desired) {
                    U addr = addresses.at(lo++);
                    U tid = addr >> light_pos_bits, pos = addr & ((1U << light_pos_bits) - 1);
                    if (pos < phase) continue;
                    U x = pos - phase;
                    if (x >= valid_starts[tid] || word_at(tid, x) != full) continue;
                    emit_tile(tid, x, s_q);
                }
            }
        };
        find_one(q_fwd, 0);
        find_one(revcomp_word(q_fwd, k), 1);
        sort(out.begin(), out.end());
        return out;
    }

    // Exact Deferred Tile-Space Diagonal Voting (Algorithm 2) with tile_is_rc support!
    vector<tuple<U, int32_t, U, U>> deferred_votes(string_view read) const {
        struct TileHit { U tid; U s_q; int32_t dt; };
        vector<TileHit> hits;
        auto push_addr = [&](U tid, U x, U s_q, int32_t ri) {
            int32_t dt = (s_q == 0) ? (int32_t(x) - ri) : (int32_t(x) + ri);
            hits.push_back({tid, s_q, dt});
        };
        for (U ri = 0; ri + k <= read.size(); ++ri) {
            U q_fwd = 0;
            bool ok = true;
            for (U j = 0; j < k; ++j) {
                char c = read[ri + j];
                if (c != 'A' && c != 'C' && c != 'G' && c != 'T') { ok = false; break; }
                q_fwd = (q_fwd << 2) | base4(c);
            }
            if (!ok) continue;
            for (U s_q = 0; s_q < 2; ++s_q) {
                U full = (s_q == 0) ? q_fwd : revcomp_word(q_fwd, k);
                auto [anchor, phase] = minimizer(full);
                if (binary_search(heavy.begin(), heavy.end(), anchor)) {
                    if (!group_keys.empty()) {
                        auto it = lower_bound(group_keys.begin(), group_keys.end(), full);
                        if (it != group_keys.end() && *it == full) {
                            size_t g = size_t(it - group_keys.begin());
                            for (U i = group_starts[g]; i < group_starts[g + 1]; ++i)
                                push_addr(group_addresses[i] >> 10, group_addresses[i] & 1023U, s_q, int32_t(ri));
                        }
                    } else {
                        for (auto it = lower_bound(direct.begin(), direct.end(), V(full) << 32);
                             it != direct.end() && U(*it >> 32) == full; ++it)
                            push_addr(U(*it) >> 10, U(*it) & 1023U, s_q, int32_t(ri));
                    }
                } else {
                    U bucket = anchor >> lows.width;
                    U desired = anchor & ((1U << lows.width) - 1);
                    U lo = offsets[bucket], end = offsets[bucket + 1], hi = end;
                    while (lo < hi) { U mid = lo + (hi - lo) / 2; if (lows.at(mid) < desired) lo = mid + 1; else hi = mid; }
                    while (lo < end && lows.at(lo) == desired) {
                        U addr = addresses.at(lo++);
                        U tid = addr >> light_pos_bits, pos = addr & ((1U << light_pos_bits) - 1);
                        if (pos < phase) continue;
                        U x = pos - phase;
                        if (x >= valid_starts[tid] || word_at(tid, x) != full) continue;
                        push_addr(tid, x, s_q, int32_t(ri));
                    }
                }
            }
        }
        sort(hits.begin(), hits.end(), [](const TileHit& a, const TileHit& b) {
            return tie(a.tid, a.s_q, a.dt) < tie(b.tid, b.s_q, b.dt);
        });
        struct Vote { U rid; int32_t diag; U strand; U w; };
        vector<Vote> raw;
        for (size_t i = 0; i < hits.size();) {
            size_t j = i + 1;
            while (j < hits.size() && hits[j].tid == hits[i].tid && hits[j].s_q == hits[i].s_q && hits[j].dt == hits[i].dt) ++j;
            U w = U(j - i);
            U tid = hits[i].tid, s_q = hits[i].s_q;
            int32_t dt = hits[i].dt;
            U vt = valid_starts[tid];
            for (const auto& o : tile_occ[tid]) {
                if (!mode_clmt || o[2] == 0) {
                    raw.push_back({o[0], int32_t(int64_t(o[1]) + int64_t(dt)), s_q, w});
                } else {
                    raw.push_back({o[0], int32_t(int64_t(o[1]) + int64_t(vt) - 1LL - int64_t(dt)), s_q ^ 1U, w});
                }
            }
            i = j;
        }
        sort(raw.begin(), raw.end(), [](const Vote& a, const Vote& b) {
            return tie(a.rid, a.diag, a.strand) < tie(b.rid, b.diag, b.strand);
        });
        vector<tuple<U, int32_t, U, U>> merged;
        for (size_t i = 0; i < raw.size();) {
            U sum_w = raw[i].w;
            size_t j = i + 1;
            while (j < raw.size() && raw[j].rid == raw[i].rid && raw[j].diag == raw[i].diag && raw[j].strand == raw[i].strand)
                sum_w += raw[j++].w;
            merged.emplace_back(raw[i].rid, raw[i].diag, raw[i].strand, sum_w);
            i = j;
        }
        return merged;
    }
};

static vector<string> read_fasta_runs(const string& path, U k) {
    ifstream in(path);
    if (!in) throw runtime_error("cannot open " + path);
    vector<string> runs;
    string line, cur;
    auto flush_seq = [&]() {
        string run;
        for (char c : cur) {
            char u = char(toupper(static_cast<unsigned char>(c)));
            if (u == 'A' || u == 'C' || u == 'G' || u == 'T') run.push_back(u);
            else { if (run.size() >= k) runs.push_back(move(run)); run.clear(); }
        }
        if (run.size() >= k) runs.push_back(move(run));
        cur.clear();
    };
    while (getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') flush_seq();
        else cur += line;
    }
    flush_seq();
    return runs;
}

static int run_self_test() {
    auto rc_str = [](const string& s) {
        string out(s.size(), 'A');
        static const char C[4] = {'T', 'G', 'C', 'A'};
        for (size_t i = 0; i < s.size(); ++i) out[s.size() - 1 - i] = C[base4(s[i])];
        return out;
    };
    vector<string> runs;
    uint64_t rng = 0x9e3779b97f4a7c15ULL;
    auto next_seq = [&](size_t len) {
        static const char B[4] = {'A', 'C', 'G', 'T'};
        string s(len, 'A');
        for (size_t i = 0; i < len; ++i) { rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27; s[i] = B[(rng * 2685821657736338717ULL) & 3ULL]; }
        return s;
    };
    runs.push_back(next_seq(1200));
    runs.push_back(string(350, 'A') + next_seq(120) + string(351, 'C'));
    runs.push_back("AAAAAAAATTTTTTTT");
    runs.push_back(next_seq(15));
    vector<string> rc_runs;
    for (const auto& s : runs) rc_runs.push_back(rc_str(s));
    for (U s_try : {16u, 12u}) {
        ClmtIndex a, b;
        a.mode_clmt = b.mode_clmt = true;
        a.r = b.r = 23; a.s_len = b.s_len = s_try; a.M = b.M = 256;
        auto sa = a.build(runs), sb = b.build(rc_runs);
        if (sa.distinct_tiles != sb.distinct_tiles || sa.total_origins != sb.total_origins || sa.heavy_anchors != sb.heavy_anchors) {
            cerr << "SELF_TEST_FAIL RC invariance s=" << s_try << "\n";
            return 2;
        }
        if (s_try == 16u) {
            ClmtIndex cdc; cdc.mode_clmt = false;
            cdc.build(runs);
            for (const auto& rseq : runs) {
                for (U i = 0; i + 15 <= rseq.size(); ++i) {
                    U w = 0;
                    for (U j = 0; j < 15; ++j) w = (w << 2) | base4(rseq[i + j]);
                    if (a.locate(w) != cdc.locate(w)) {
                        cerr << "SELF_TEST_FAIL Locate mismatch\n";
                        return 3;
                    }
                }
            }
        }
    }
    cout << "SELF_TEST_PASS (Theorem 1 exactness + 0-tile RC invariance for s=16 and s=12)\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc == 1) return run_self_test();
    if (argc < 3) {
        cerr << "Usage: test_clmt [no args = self-test] | <mode: clmt|cdc|reg48|audit> <fasta> [r=23] [s=16] [M=256]\n";
        return 1;
    }
    string mode = argv[1];
    string fa = argv[2];
    U r = (argc > 3) ? U(stoul(argv[3])) : 23;
    U s_len = (argc > 4) ? U(stoul(argv[4])) : 16;
    U M = (argc > 5) ? U(stoul(argv[5])) : 256;

    auto runs = read_fasta_runs(fa, 15);
    if (mode == "audit") {
        // Exhaustive exactness audit: CLMT vs Forward CDC on Locate AND Deferred Votes!
        ClmtIndex idx_clmt, idx_cdc;
        idx_clmt.mode_clmt = true; idx_clmt.r = r; idx_clmt.s_len = s_len; idx_clmt.M = M;
        idx_cdc.mode_clmt = false;
        auto st_clmt = idx_clmt.build(runs);
        auto st_cdc = idx_cdc.build(runs);
        // Check EVERY distinct k-mer in runs!
        vector<U> words;
        for (const auto& s : runs) {
            for (U i = 0; i + 15 <= s.size(); ++i) {
                U w = 0;
                for (U j = 0; j < 15; ++j) w = (w << 2) | base4(s[i + j]);
                words.push_back(w);
            }
        }
        sort(words.begin(), words.end());
        words.erase(unique(words.begin(), words.end()), words.end());
        size_t total_hits = 0;
        for (U w : words) {
            auto h1 = idx_clmt.locate(w);
            auto h2 = idx_cdc.locate(w);
            if (h1 != h2) {
                cerr << "LOCATE MISMATCH for word " << w << " clmt=" << h1.size() << " cdc=" << h2.size() << "\n";
                return 2;
            }
            total_hits += h1.size();
        }
        // Check Algorithm 2 exact diagonal votes on 50 simulated reads (both forward & revcomp!)
        size_t total_vote_tuples = 0;
        for (size_t idx = 0; idx < min<size_t>(runs.size(), 25); ++idx) {
            const string& s = runs[idx];
            if (s.size() < 120) continue;
            string r1 = s.substr(10, 100);
            string r2 = revcomp_str(r1);
            for (const string& rd : {r1, r2}) {
                auto v1 = idx_clmt.deferred_votes(rd);
                auto v2 = idx_cdc.deferred_votes(rd);
                if (v1 != v2) {
                    cerr << "VOTE MISMATCH on read idx=" << idx << " clmt=" << v1.size() << " cdc=" << v2.size() << "\n";
                    return 3;
                }
                total_vote_tuples += v1.size();
            }
        }
        cout << "AUDIT_PASS words=" << words.size() << " locate_hits=" << total_hits
             << " vote_tuples=" << total_vote_tuples
             << " clmt_tiles=" << st_clmt.distinct_tiles << " clmt_bytes=" << st_clmt.total_bytes
             << " cdc_tiles=" << st_cdc.distinct_tiles << " cdc_bytes=" << st_cdc.total_bytes << "\n";
        return 0;
    }

    ClmtIndex idx;
    if (mode == "clmt") { idx.mode_clmt = true; idx.r = r; idx.s_len = s_len; idx.M = M; }
    else if (mode == "cdc") { idx.mode_clmt = false; idx.reg_w = 0; }
    else if (mode == "reg48") { idx.mode_clmt = false; idx.reg_w = 48; }
    else throw runtime_error("unknown mode");
    auto st = idx.build(runs);
    cout << mode << " tiles=" << st.distinct_tiles << " origins=" << st.total_origins
         << " heavy=" << st.heavy_anchors << " mean_len=" << st.mean_tile_len
         << " dna=" << st.dna_bytes << " orig_b=" << st.origins_bytes
         << " light_b=" << st.light_bytes << " heavy_b=" << st.heavy_bytes
         << " total=" << st.total_bytes << "\n";
    return 0;
}
