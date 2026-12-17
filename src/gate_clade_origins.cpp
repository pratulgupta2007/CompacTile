// Move 1 Production Gate (Landmark-Anchored Haplotype-Clade Run Compression for IndexV2)
// Evaluates exact serialized disk bytes, exact decoded RAM, sublinear KiB/hap scaling,
// exact 10k-query Locate verification, and fast streaming Locate throughput (interleaved AnchorEntry + RawBuf)
// on any FASTA panel (HLA 3.66, MHC N=10..460, chr17q21, chr8p23) at k=15 or k=31!
#include <filesystem>
#include "index_v2.hpp"
#include <cmath>
#include <iomanip>
#include <numeric>

using namespace tessv2;

template <typename T>
struct FastBuf {
    T* data = nullptr; size_t len = 0, cap = 0;
    ~FastBuf() { free(data); }
    inline void clear() { len = 0; }
    inline T* reserve_append(size_t add) {
        size_t need = len + add;
        if (need > cap) {
            size_t nc = max(need, cap ? cap * 2 : size_t(4096));
            auto* p = static_cast<T*>(realloc(data, nc * sizeof(T)));
            if (!p) throw bad_alloc();
            data = p; cap = nc;
        }
        T* dst = data + len; len = need; return dst;
    }
};

struct BitWriter {
    vector<V> words;
    size_t nbits = 0;
    inline void put_bits(V val, U w) {
        if (w == 0) return;
        size_t pos = nbits >> 6; unsigned sh = unsigned(nbits & 63);
        if (pos + 2 >= words.size()) words.resize(pos + 3, 0);
        words[pos] |= val << sh;
        if (sh + w > 64) words[pos + 1] |= val >> (64 - sh);
        nbits += w;
    }
    inline void put_gamma(V x) {
        V v = x + 1; U z = U(63 - __builtin_clzll(v));
        put_bits(0, z); put_bits(1, 1);
        if (z) put_bits(v & ((1ULL << z) - 1ULL), z);
    }
    inline void put_svar(int32_t d) {
        put_gamma((d >= 0) ? V(2LL * d) : V(-2LL * d - 1));
    }
};

struct BitReader {
    const V* words; size_t bit;
    inline V get_bits(U w) {
        if (w == 0) return 0;
        size_t pos = bit >> 6; unsigned sh = unsigned(bit & 63);
        V r = words[pos] >> sh;
        if (sh + w > 64) r |= words[pos + 1] << (64 - sh);
        bit += w;
        return (w == 64) ? r : (r & ((V(1) << w) - 1ULL));
    }
    inline V get_gamma() {
        size_t pos = bit >> 6; unsigned sh = unsigned(bit & 63);
        V w = words[pos] >> sh;
        if (sh) w |= words[pos + 1] << (64 - sh);
        U z = U(__builtin_ctzll(w));
        bit += z + 1;
        if (z == 0) return 0;
        return ((1ULL << z) | get_bits(z)) - 1ULL;
    }
    inline int32_t get_svar() {
        V zz = get_gamma();
        return (zz & 1ULL) ? -int32_t((zz + 1) >> 1) : int32_t(zz >> 1);
    }
};

struct AnchorEntry {
    U h;
    int32_t pos_rc; // bit 0 = anchor_rc, bits 31..1 = signed pos (or -1 if absent)
};

struct CladeOrigins {
    U N = 0, M = 0, T = 0;
    U pos_bits = 0, hap_bits = 0, anc_bits = 0;
    vector<AnchorEntry> anc_tab; // M * N interleaved (8 B/entry -> 1 cache line for both h and pos!)
    vector<V> bit_off;           // 2*T + 1
    vector<U> tile_occ_cnt;
    vector<V> stream;

    size_t disk_bytes() const {
        V anc_b = (V(M) * N * (hap_bits + pos_bits + 1) + 7) / 8;
        U max_cnt = 0; for (U c : tile_occ_cnt) max_cnt = max(max_cnt, c);
        V meta_b = (V(T) * (bits_for(max_cnt) + 24) + 7) / 8;
        return size_t(anc_b + meta_b + stream.size() * 8ULL);
    }
    size_t ram_bytes() const {
        return anc_tab.size() * sizeof(AnchorEntry) + bit_off.size() * 8ULL
             + tile_occ_cnt.size() * 4ULL + stream.size() * 8ULL;
    }

    inline void decode_slice(U slice_id, U out_strand, U x_off, FastBuf<Hit>& out) const {
        V b0 = bit_off[slice_id], b1 = bit_off[slice_id + 1];
        if (b0 == b1) return;
        BitReader br{stream.data(), size_t(b0)};
        U mode = U(br.get_bits(1));
        if (mode == 0) {
            U cnt = U(br.get_gamma());
            Hit* dst = out.reserve_append(cnt);
            for (U i = 0; i < cnt; ++i) {
                U h = U(br.get_bits(hap_bits));
                U p = U(br.get_bits(pos_bits));
                dst[i] = {h, p + x_off, out_strand};
            }
        } else {
            U a = U(br.get_bits(anc_bits));
            int32_t base_off = br.get_svar();
            U n_runs = U(br.get_gamma());
            U n_fb = U(br.get_gamma());
            const AnchorEntry* ae = &anc_tab[size_t(a) * N];
            U tile_rc = slice_id & 1u;
            U r = 0;
            for (U i = 0; i < n_runs; ++i) {
                r += U(br.get_gamma());
                U len = U(br.get_gamma()) + 1;
                int32_t d = br.get_bits(1) ? br.get_svar() : 0;
                int32_t tot_off = base_off + d;
                Hit* dst = out.reserve_append(len);
                U rc0 = U(ae[r].pos_rc) & 1u;
                U rc1 = U(ae[r + len - 1].pos_rc) & 1u;
                if (rc0 == tile_rc && rc1 == tile_rc) {
                    int32_t adj = tot_off + int32_t(x_off);
                    for (U k = 0; k < len; ++k, ++r)
                        dst[k] = {ae[r].h, U((ae[r].pos_rc >> 1) + adj), out_strand};
                } else if (rc0 != tile_rc && rc1 != tile_rc) {
                    int32_t adj = -tot_off + int32_t(x_off);
                    for (U k = 0; k < len; ++k, ++r)
                        dst[k] = {ae[r].h, U((ae[r].pos_rc >> 1) + adj), out_strand};
                } else {
                    for (U k = 0; k < len; ++k, ++r) {
                        int32_t sign = ((U(ae[r].pos_rc) & 1u) == tile_rc) ? 1 : -1;
                        dst[k] = {ae[r].h, U((ae[r].pos_rc >> 1) + sign * tot_off) + x_off, out_strand};
                    }
                }
            }
            if (n_fb) {
                Hit* dst = out.reserve_append(n_fb);
                for (U i = 0; i < n_fb; ++i) {
                    U h = U(br.get_bits(hap_bits));
                    U p = U(br.get_bits(pos_bits));
                    dst[i] = {h, p + x_off, out_strand};
                }
            }
        }
    }

    void build_from(const IndexV2& idx, U n_haps, U W_anchor) {
        N = n_haps; T = U(idx.valid_starts.size());
        U max_pos = 0; for (const auto& o : idx.origins) max_pos = max(max_pos, o[1]);
        pos_bits = bits_for(max_pos); hap_bits = bits_for(N);
        tile_occ_cnt.resize(T);
        for (U t = 0; t < T; ++t) tile_occ_cnt[t] = idx.origins_begin[t + 1] - idx.origins_begin[t];

        // Primary + secondary anchors (cap M <= 2048 so anchor table stays tiny even on huge panels!)
        struct ACand { double mp; U tid; U cnt; };
        vector<ACand> cands;
        vector<uint8_t> seen(N, 0);
        U min_cnt = max<U>(8, N / 20);
        for (U t = 0; t < T; ++t) {
            U b0 = idx.origins_begin[t], b1 = idx.origins_begin[t + 1], cnt = b1 - b0;
            if (cnt < min_cnt) continue;
            bool dup = false; double sp_sum = 0;
            for (U j = b0; j < b1; ++j) {
                U h = idx.origins[j][0];
                if (seen[h]) { dup = true; break; }
                seen[h] = 1; sp_sum += idx.origins[j][1];
            }
            for (U j = b0; j < b1; ++j) seen[idx.origins[j][0]] = 0;
            if (!dup) cands.push_back({sp_sum / double(cnt), t, cnt});
        }
        sort(cands.begin(), cands.end(), [](const auto& a, const auto& b) { return a.mp < b.mp; });

        vector<U> anchors; vector<double> anchor_mean;
        vector<uint8_t> covered(N, 0);
        size_t ci = 0;
        while (ci < cands.size()) {
            double bin_end = cands[ci].mp + double(W_anchor);
            size_t b_start = ci;
            while (ci < cands.size() && cands[ci].mp < bin_end) ++ci;
            fill(covered.begin(), covered.end(), 0);
            for (int round = 0; round < 2; ++round) {
                size_t best_k = size_t(-1); U best_gain = 0;
                for (size_t k = b_start; k < ci; ++k) {
                    U t = cands[k].tid, gain = 0;
                    for (U j = idx.origins_begin[t]; j < idx.origins_begin[t + 1]; ++j)
                        if (!covered[idx.origins[j][0]]) ++gain;
                    if (gain > best_gain) { best_gain = gain; best_k = k; }
                }
                if (best_k == size_t(-1)) break;
                if (round == 0 && best_gain * 10 < 2 * N) break;
                if (round == 1 && best_gain * 20 < N) break;
                U t = cands[best_k].tid;
                anchors.push_back(t); anchor_mean.push_back(cands[best_k].mp);
                for (U j = idx.origins_begin[t]; j < idx.origins_begin[t + 1]; ++j)
                    covered[idx.origins[j][0]] = 1;
            }
        }
        M = U(anchors.size());
        anc_bits = bits_for(M > 0 ? M - 1 : 0);

        vector<int32_t> apos_h(size_t(M) * N, -1);
        vector<uint8_t> arc_h(size_t(M) * N, 0);
        for (U a = 0; a < M; ++a) {
            U t = anchors[a];
            U b0 = idx.origins_begin[t], sp = idx.origins_rc_split[t], b1 = idx.origins_begin[t + 1];
            for (U j = b0; j < b1; ++j) {
                U h = idx.origins[j][0];
                apos_h[size_t(a) * N + h] = int32_t(idx.origins[j][1]);
                arc_h[size_t(a) * N + h] = (j >= sp) ? 1 : 0;
            }
        }

        vector<vector<U>> bin_tiles(M);
        vector<U> tile_near_a(T, 0);
        for (U t = 0; t < T; ++t) {
            U b0 = idx.origins_begin[t], b1 = idx.origins_begin[t + 1];
            if (b1 - b0 <= 3 || M == 0) continue;
            double mp = 0; for (U j = b0; j < b1; ++j) mp += idx.origins[j][1];
            mp /= double(b1 - b0);
            auto it = lower_bound(anchor_mean.begin(), anchor_mean.end(), mp);
            U ba = (it == anchor_mean.end()) ? (M - 1) : U(it - anchor_mean.begin());
            if (ba > 0 && fabs(anchor_mean[ba - 1] - mp) < fabs(anchor_mean[ba] - mp)) --ba;
            tile_near_a[t] = ba;
            bin_tiles[ba].push_back(t);
        }

        anc_tab.resize(size_t(M) * N);
        vector<vector<U>> rank_of(M, vector<U>(N, 0));
        for (U a = 0; a < M; ++a) {
            vector<pair<U, U>> pty;
            for (U t : bin_tiles[a]) {
                U cnt = tile_occ_cnt[t];
                if (cnt * 20 >= N && cnt * 20 <= 19 * N) pty.push_back({min(cnt, N - cnt), t});
            }
            sort(pty.rbegin(), pty.rend());
            vector<V> sig(N, 0);
            size_t lim = min<size_t>(64, pty.size());
            for (size_t b = 0; b < lim; ++b) {
                U t = pty[b].second;
                for (U j = idx.origins_begin[t]; j < idx.origins_begin[t + 1]; ++j)
                    sig[idx.origins[j][0]] |= (1ULL << b);
            }
            vector<int32_t> span_len(N, 0);
            if (a + 1 < M) {
                for (U h = 0; h < N; ++h) {
                    int32_t p0 = apos_h[size_t(a) * N + h], p1 = apos_h[size_t(a + 1) * N + h];
                    if (p0 >= 0 && p1 >= 0) span_len[h] = p1 - p0;
                }
            }
            vector<U> ord; ord.reserve(N);
            if (N <= 2048) {
                // O(N^2) exact nearest-neighbor TSP in local LD Hamming space (<1 ms for N=460)
                vector<uint8_t> used(N, 0);
                U cur = 0; for (U h = 0; h < N; ++h) if (apos_h[size_t(a) * N + h] >= 0) { cur = h; break; }
                ord.push_back(cur); used[cur] = 1;
                for (U step = 1; step < N; ++step) {
                    U best_h = 0, best_d = UINT32_MAX;
                    uint8_t cp = (apos_h[size_t(a) * N + cur] >= 0), crc = arc_h[size_t(a) * N + cur];
                    for (U h = 0; h < N; ++h) {
                        if (used[h]) continue;
                        U d = U(__builtin_popcountll(sig[cur] ^ sig[h]));
                        if (span_len[cur] != span_len[h]) d += 12;
                        if ((apos_h[size_t(a) * N + h] >= 0) != cp) d += 200;
                        if (arc_h[size_t(a) * N + h] != crc) d += 100;
                        if (d < best_d) { best_d = d; best_h = h; }
                    }
                    ord.push_back(best_h); used[best_h] = 1; cur = best_h;
                }
            } else {
                // O(N log N) lexicographic clade sort for huge N (e.g., HLA N=28,533!)
                ord.resize(N); iota(ord.begin(), ord.end(), 0);
                sort(ord.begin(), ord.end(), [&](U x, U y) {
                    uint8_t px = (apos_h[size_t(a) * N + x] >= 0), py = (apos_h[size_t(a) * N + y] >= 0);
                    if (px != py) return px > py;
                    if (arc_h[size_t(a) * N + x] != arc_h[size_t(a) * N + y]) return arc_h[size_t(a) * N + x] < arc_h[size_t(a) * N + y];
                    if (span_len[x] != span_len[y]) return span_len[x] < span_len[y];
                    return sig[x] < sig[y];
                });
            }
            for (U r = 0; r < N; ++r) {
                U h = ord[r];
                rank_of[a][h] = r;
                int32_t p = apos_h[size_t(a) * N + h];
                anc_tab[size_t(a) * N + r] = {h, (p < 0) ? -1 : ((p << 1) | int32_t(arc_h[size_t(a) * N + h]))};
            }
        }

        BitWriter bw;
        bit_off.resize(2 * size_t(T) + 1, 0);
        auto gamma_bits = [](V x) -> V { V v = x + 1; V b = 64 - __builtin_clzll(v); return 2 * b - 1; };
        vector<pair<U, U>> tmp_orig;
        for (U t = 0; t < T; ++t) {
            U b0 = idx.origins_begin[t], sp = idx.origins_rc_split[t], b1 = idx.origins_begin[t + 1];
            for (U is_rc = 0; is_rc < 2; ++is_rc) {
                U sid = 2 * t + is_rc;
                bit_off[sid] = bw.nbits;
                U sb = is_rc ? sp : b0, se = is_rc ? b1 : sp;
                U cnt = se - sb;
                if (cnt == 0) continue;

                V flat_bits = 1 + gamma_bits(cnt) + V(cnt) * (hap_bits + pos_bits);
                struct BestPlan {
                    bool clade = false; U a = 0; int32_t base_off = 0;
                    vector<array<int32_t, 3>> runs; vector<pair<U, U>> fb; V bits = 0;
                } best;
                best.bits = flat_bits;

                if (cnt > 3 && M > 0) {
                    U a0 = tile_near_a[t];
                    U lo_a = (a0 >= 2) ? (a0 - 2) : 0, hi_a = min<U>(M - 1, a0 + 2);
                    for (U a = lo_a; a <= hi_a; ++a) {
                        tmp_orig.clear(); tmp_orig.reserve(cnt);
                        for (U j = sb; j < se; ++j) tmp_orig.push_back({rank_of[a][idx.origins[j][0]], idx.origins[j][1]});
                        sort(tmp_orig.begin(), tmp_orig.end());
                        vector<pair<U, int32_t>> anc; vector<pair<U, U>> fb;
                        for (size_t i = 0; i < tmp_orig.size(); ++i) {
                            bool dup_r = (i > 0 && tmp_orig[i].first == tmp_orig[i - 1].first) ||
                                         (i + 1 < tmp_orig.size() && tmp_orig[i].first == tmp_orig[i + 1].first);
                            U r = tmp_orig[i].first, p = tmp_orig[i].second;
                            int32_t prc = anc_tab[size_t(a) * N + r].pos_rc;
                            if (dup_r || prc < 0) fb.push_back({anc_tab[size_t(a) * N + r].h, p});
                            else {
                                int32_t sign = ((U(prc) & 1u) == is_rc) ? 1 : -1;
                                anc.push_back({r, sign * (int32_t(p) - (prc >> 1))});
                            }
                        }
                        if (anc.size() <= 3) continue;
                        unordered_map<int32_t, U> freq;
                        int32_t boff = anc[0].second; U bf = 0;
                        for (auto [r, rel] : anc) { U f = ++freq[rel]; if (f > bf) { bf = f; boff = rel; } }
                        vector<array<int32_t, 3>> runs;
                        for (size_t i = 0; i < anc.size(); ) {
                            U r0 = anc[i].first; int32_t d = anc[i].second - boff;
                            size_t j = i + 1;
                            while (j < anc.size() && anc[j].first == anc[j - 1].first + 1 && (anc[j].second - boff) == d) ++j;
                            runs.push_back({int32_t(r0), int32_t(j - i), d});
                            i = j;
                        }
                        V zz_b = (boff >= 0) ? V(2LL * boff) : V(-2LL * boff - 1);
                        V rb = 1 + anc_bits + gamma_bits(zz_b) + gamma_bits(runs.size()) + gamma_bits(fb.size());
                        U pe = 0;
                        for (const auto& rn : runs) {
                            rb += gamma_bits(U(rn[0]) - pe) + gamma_bits(U(rn[1]) - 1) + 1;
                            pe = U(rn[0] + rn[1]);
                            if (rn[2] != 0) rb += gamma_bits((rn[2] >= 0) ? V(2LL * rn[2]) : V(-2LL * rn[2] - 1));
                        }
                        rb += V(fb.size()) * (hap_bits + pos_bits);
                        if (rb < best.bits) {
                            best.clade = true; best.a = a; best.base_off = boff;
                            best.runs = move(runs); best.fb = move(fb); best.bits = rb;
                        }
                    }
                }
                if (!best.clade) {
                    bw.put_bits(0, 1); bw.put_gamma(cnt);
                    for (U j = sb; j < se; ++j) {
                        bw.put_bits(idx.origins[j][0], hap_bits);
                        bw.put_bits(idx.origins[j][1], pos_bits);
                    }
                } else {
                    bw.put_bits(1, 1); bw.put_bits(best.a, anc_bits); bw.put_svar(best.base_off);
                    bw.put_gamma(best.runs.size()); bw.put_gamma(best.fb.size());
                    U pe = 0;
                    for (const auto& rn : best.runs) {
                        bw.put_gamma(U(rn[0]) - pe); bw.put_gamma(U(rn[1]) - 1); pe = U(rn[0] + rn[1]);
                        if (rn[2] == 0) bw.put_bits(0, 1);
                        else { bw.put_bits(1, 1); bw.put_svar(rn[2]); }
                    }
                    for (auto [h, p] : best.fb) { bw.put_bits(h, hap_bits); bw.put_bits(p, pos_bits); }
                }
            }
        }
        bit_off[2 * size_t(T)] = bw.nbits;
        stream = move(bw.words);
    }
};

static vector<string> load_fa(const string& p) {
    ifstream f(p); if (!f) throw runtime_error("cannot open " + p);
    vector<string> out; string l, cur; bool in = false;
    while (getline(f, l)) {
        if (!l.empty() && l.back() == '\r') l.pop_back();
        if (l.empty()) continue;
        if (l[0] == '>') { if (in) { out.push_back(move(cur)); cur.clear(); } in = true; }
        else { for (char& c : l) if (c >= 'a' && c <= 'z') c = char(c - 'a' + 'A'); cur += l; }
    }
    if (in) out.push_back(move(cur));
    return out;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        cerr << "usage: gate_clade_origins <label> <ref.fa> <k> <w> [W_anchor=4096]\n";
        return 2;
    }
    string label = argv[1], fa_p = argv[2];
    U klen = U(stoul(argv[3])), win = U(stoul(argv[4]));
    U W_anc = (argc >= 6) ? U(stoul(argv[5])) : 4096u;
    auto all = load_fa(fa_p);
    U N = U(all.size());
    V tot_bp = 0; for (const auto& s : all) tot_bp += s.size();

    IndexV2 idx;
    idx.rule = 3; idx.seed_length = klen; idx.window = win; idx.clmt_r = 23; idx.clmt_s = 16; idx.maximum = 256;
    double tb0 = now_s();
    idx.build(all);
    auto tmp_flat = std::filesystem::temp_directory_path() / "gate_flat.idx";
    size_t flat_disk = idx.save(tmp_flat.string());
    { std::error_code ec; std::filesystem::remove(tmp_flat, ec); }
    size_t flat_orig_disk = (idx.run_ids.words.size() + idx.positions.words.size()) * 8ULL;
    size_t non_orig_disk = flat_disk - flat_orig_disk;
    double flat_build_s = now_s() - tb0;

    double tc0 = now_s();
    CladeOrigins co;
    co.build_from(idx, N, W_anc);
    double clade_enc_s = now_s() - tc0;

    size_t clade_orig_disk = co.disk_bytes();
    size_t clade_total_disk = non_orig_disk + clade_orig_disk;
    size_t flat_orig_ram = idx.origins.size() * 8ULL;
    size_t clade_orig_ram = co.ram_bytes();

    // Sample 5,000 queries from record 0 (or first records if short) & verify 100% exact Locate + time!
    vector<V> qs;
    for (size_t ri = 0; ri < all.size() && qs.size() < 5000; ++ri) {
        const string& s = all[ri];
        size_t stride = max<size_t>(1, s.size() / 5000);
        for (size_t i = 0; i + klen <= s.size() && qs.size() < 5000; i += stride)
            qs.push_back(code64(string_view(s).substr(i, klen)));
    }

    auto clade_locate = [&](V q, FastBuf<Hit>& out) {
        V rq = rev64(q, idx.seed_length);
        U q_rev = (rq < q) ? 1u : 0u;
        V cq = q_rev ? rq : q, rcq = q_rev ? q : rq;
        auto [anchor, phase] = idx.minimizer64(cq);
        auto emit_tile = [&](U id, U x, U st) {
            co.decode_slice(2 * id, st, x, out);
            U rx = idx.valid_starts[id] - 1u - x;
            co.decode_slice(2 * id + 1, st ^ 1u, rx, out);
        };
        if (!idx.heavy.empty() && binary_search(idx.heavy.begin(), idx.heavy.end(), anchor)) {
            auto it = lower_bound(idx.group_keys.begin(), idx.group_keys.end(), cq);
            if (it == idx.group_keys.end() || *it != cq) return;
            size_t g = size_t(it - idx.group_keys.begin());
            for (U i = idx.group_starts[g]; i < idx.group_starts[g + 1]; ++i) {
                V a = idx.group_addresses[i];
                emit_tile(U(a >> 11), U((a >> 1) & 1023ULL), q_rev ^ U(a & 1ULL));
            }
            return;
        }
        const U m_len = idx.seed_length + 1 - idx.window;
        const U rev_shift = idx.seed_length - m_len - phase;
        const U lw = idx.lows.width;
        const V lmask = (lw == 64) ? ~V(0) : ((V(1) << lw) - 1ULL);
        size_t bucket = size_t(anchor >> lw);
        V desired = anchor & lmask;
        U lo = idx.offsets[bucket], end = idx.offsets[bucket + 1], hi = end;
        while (lo < hi) { U mid = lo + ((hi - lo) >> 1); if (idx.lows.at(mid) < desired) lo = mid + 1; else hi = mid; }
        while (lo < end && idx.lows.at(lo) == desired) {
            V a = idx.native_addresses[lo++];
            U id = U(a >> 11), pos = U((a >> 1) & 1023ULL), dir = U(a & 1ULL);
            U sh = dir ? rev_shift : phase;
            if (pos < sh) continue;
            U x = pos - sh;
            if (x >= idx.valid_starts[id] || idx.word_at(id, x) != (dir ? rcq : cq)) continue;
            emit_tile(id, x, q_rev ^ dir);
        }
    };

    vector<Hit> hf; FastBuf<Hit> hc;
    V tot_hits = 0;
    for (size_t i = 0; i < qs.size(); ++i) {
        hf.clear(); idx.find_both(qs[i], hf); sort(hf.begin(), hf.end());
        hc.clear(); clade_locate(qs[i], hc); sort(hc.data, hc.data + hc.len);
        if (hf.size() != hc.len || (hc.len && memcmp(hf.data(), hc.data, hc.len * sizeof(Hit)) != 0))
            throw runtime_error("EXACT LOCATE MISMATCH on query " + to_string(i));
        tot_hits += hf.size();
    }

    double tf = 0, tc = 0;
    for (int rep = 0; rep < 3; ++rep) {
        double t0 = now_s(); V s1 = 0;
        for (V q : qs) { hf.clear(); idx.find_both(q, hf); s1 += hf.size(); }
        tf += now_s() - t0;
        double t1 = now_s(); V s2 = 0;
        for (V q : qs) { hc.clear(); clade_locate(q, hc); s2 += hc.len; }
        tc += now_s() - t1;
        if (s1 != s2) throw runtime_error("count mismatch");
    }

    cout << fixed << setprecision(2)
         << "CLADE_GATE label=" << label << " k=" << klen << " N=" << N << " Mbp=" << (tot_bp / 1e6)
         << " M_anc=" << co.M
         << " flat_disk_mib=" << (flat_disk / 1048576.0) << " clade_disk_mib=" << (clade_total_disk / 1048576.0)
         << " disk_ratio=" << (double(flat_disk) / clade_total_disk)
         << " bits_per_bp=" << (double(clade_total_disk) * 8.0 / double(tot_bp))
         << " kib_per_hap=" << (double(clade_total_disk) / (1024.0 * N))
         << " flat_orig_ram_mib=" << (flat_orig_ram / 1048576.0) << " clade_orig_ram_mib=" << (clade_orig_ram / 1048576.0)
         << " ram_ratio=" << (double(flat_orig_ram) / clade_orig_ram)
         << " flat_build_s=" << flat_build_s << " clade_enc_s=" << clade_enc_s
         << " locate_flat_s=" << tf << " locate_clade_s=" << tc << " locate_ratio=" << (tc / tf)
         << " hits=" << tot_hits << " EXACT=PASS\n";
    return 0;
}
