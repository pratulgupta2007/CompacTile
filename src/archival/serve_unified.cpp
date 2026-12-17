#include "index.inc"
#include "move_api.hpp"
#include <cstdlib>

extern "C" {
void dense_close(void*);
void* dense_open(const char*);
void dense_buffer(const void*, const char*, void*, Tuple* (*)(void*, size_t));
size_t dense_count(const void*, const char*);
void* wm_cached_open(const char*);
void wm_cached_close(void*);
void wm_buffer(void*, const char*, void*, Tuple* (*)(void*, size_t));
}

struct RawTupleBuf {
    Tuple* data = nullptr;
    size_t len = 0;
    size_t cap = 0;
    ~RawTupleBuf() { free(data); }
    Tuple* alloc_uninit(size_t n) {
        if (n > cap) {
            size_t nc = max(n, cap ? cap * 2 : size_t(4096));
            auto* p = static_cast<Tuple*>(realloc(data, nc * sizeof(Tuple)));
            if (!p) throw bad_alloc();
            data = p;
            cap = nc;
        }
        len = n;
        return data;
    }
};

Tuple* allocate_hits_raw(void* ctx, size_t n) {
    return static_cast<RawTupleBuf*>(ctx)->alloc_uninit(n);
}

static void order_hits_span(Tuple* data, size_t len, RawTupleBuf& scratch) {
    if (len < 512) {
        sort(data, data + len);
        return;
    }
    Tuple* cur = data;
    Tuple* tmp = scratch.alloc_uninit(len);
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
    if (cur != data) memcpy(data, cur, len * sizeof(Tuple));
}

string spelling(U word) {
    string s(15, 'A');
    for (int i = 14; i >= 0; --i) {
        s[i] = "ACGT"[word & 3];
        word >>= 2;
    }
    return s;
}

int main(int argc, char** argv) {
    if (argc != 6) throw runtime_error("usage: build|stats|audit|time arm index query-file reference");
    string op = argv[1], arm = argv[2], file = argv[3], qfile = argv[4], ref = argv[5];

    if (op == "build") {
        if (arm == "move_rlzsa") { build_move("rlz", file, lines(ref, true)); return 0; }
        if (arm == "move_move") { build_move("move", file, lines(ref, true)); return 0; }
        throw runtime_error("unsupported build arm: " + arm);
    }

    if (op == "stats") {
        Index idx;
        idx.load(file);
        cout << idx.valid_starts.size() << " "
             << (idx.origins_begin.empty() ? 0 : idx.origins_begin.back()) << " "
             << idx.heavy.size() << "\n";
        return 0;
    }

    auto queries = lines(qfile);
    if (queries.empty()) throw runtime_error("empty query stream");
    for (auto& q : queries)
        if (q.size() != 15 || q.find_first_not_of("ACGT") != string::npos)
            throw runtime_error("invalid 15-mer query");

    double t = now();
    auto labels = lines("ids");
    if (labels.empty()) throw runtime_error("missing accession ids");

    Index idx;
    unique_ptr<MoveBackend> mv;
    void* pf = nullptr;
    bool is_pf_dense = (arm == "pf2_dense");
    bool is_pf_wm = (arm == "pf2_sbv4" || arm == "pf2_sbv8" || arm == "pf2_minimal");
    vector<array<U, 2>> projection;

    if (arm == "move_rlzsa") {
        mv.reset(open_move("rlz", file));
    } else if (arm == "move_move") {
        mv.reset(open_move("move", file));
    } else if (is_pf_dense) {
        pf = dense_open(file.c_str());
    } else if (is_pf_wm) {
        pf = wm_cached_open(file.c_str());
    } else if (arm == "clmt_packed" || arm == "clmt_decoded" || arm == "content_packed" || arm == "content_decoded" || arm == "regular_packed") {
        idx.load(file);
        ifstream f(file, ios::binary);
        f.exceptions(ios::failbit | ios::badbit);
        f.seekg(-streamoff(12 + 8ULL * labels.size()), ios::end);
        U seed;
        get(f, seed);
        take(f, projection);
        if (seed != 15 || projection.size() != labels.size())
            throw runtime_error("bad projection sidecar");
        for (U i = 0; i < projection.size(); ++i)
            if (projection[i] != array<U, 2>{i, 0})
                throw runtime_error("non-identity projection");
    } else {
        throw runtime_error("unknown arm: " + arm);
    }

    unique_ptr<void, void (*)(void*)> pf_guard(pf, is_pf_dense ? dense_close : wm_cached_close);
    double load_s = now() - t;
    vector<Tuple> vec_hits;
    RawTupleBuf pf_buf, scratch_buf;
    Tuple* hit_ptr = nullptr;
    size_t hit_len = 0;

    auto locate_raw = [&](const string& q) {
        if (is_pf_dense) {
            pf_buf.len = 0;
            dense_buffer(pf, q.data(), &pf_buf, allocate_hits_raw);
            hit_ptr = pf_buf.data;
            hit_len = pf_buf.len;
        } else if (is_pf_wm) {
            pf_buf.len = 0;
            wm_buffer(pf, q.data(), &pf_buf, allocate_hits_raw);
            hit_ptr = pf_buf.data;
            hit_len = pf_buf.len;
        } else {
            vec_hits.clear();
            if (mv) {
                mv->lookup(q, 0, vec_hits);
                mv->lookup(rc(q), 1, vec_hits);
            } else {
                U key = code(q);
                idx.find(key, 0, vec_hits);
                idx.find(rev(key), 1, vec_hits);
                for (auto& h : vec_hits) {
                    auto loc = projection[h[0]];
                    h[0] = loc[0];
                    h[1] += loc[1];
                }
            }
            hit_ptr = vec_hits.data();
            hit_len = vec_hits.size();
        }
    };
    auto locate = [&](const string& q) {
        locate_raw(q);
        order_hits_span(hit_ptr, hit_len, scratch_buf);
    };

    if (op == "audit") {
        auto seq = lines(ref, true);
        if (seq.size() != labels.size()) throw runtime_error("record count mismatch");
        unordered_map<U, U> counts;
        for (const auto& s : seq) {
            U key = 0;
            for (size_t i = 0; i < s.size(); ++i) {
                key = ((key << 2) | base4(s[i])) & 0x3fffffff;
                if (i >= 14) {
                    ++counts[key];
                    counts.try_emplace(rev(key), 0);
                }
            }
        }
        auto check = [&](const string& q) {
            locate(q);
            U key = code(q), back = rev(key);
            auto count_fn = [&](U v) {
                auto it = counts.find(v);
                return it == counts.end() ? 0u : it->second;
            };
            if (hit_len != V(count_fn(key)) + count_fn(back))
                throw runtime_error("multiplicity mismatch on " + q);
            string reverse = rc(q);
            for (size_t i = 0; i < hit_len; ++i) {
                auto h = hit_ptr[i];
                const auto& s = seq.at(h[0]);
                if ((i && !(hit_ptr[i - 1] < h)) || h[2] > 1 || V(h[1]) + 15 > s.size() ||
                    s.compare(h[1], 15, h[2] ? reverse : q) != 0)
                    throw runtime_error("tuple mismatch on " + q);
            }
            return hit_len;
        };
        V total = 0, donor = 0;
        vector<size_t> multiplicities;
        for (auto& kv : counts) total += check(spelling(kv.first));
        U absent = 0;
        for (U j = 0; absent < 4096; ++j) {
            U k = mix(j) & 0x3fffffff;
            if (!counts.count(k)) {
                check(spelling(k));
                ++absent;
            }
        }
        for (auto& q : queries) {
            auto n = check(q);
            donor += n;
            multiplicities.push_back(n);
        }
        sort(multiplicities.begin(), multiplicities.end());
        cout << counts.size() << " " << total << " " << absent << " " << donor << " "
             << count(multiplicities.begin(), multiplicities.end(), 0) << " "
             << multiplicities[multiplicities.size() / 2] << " "
             << multiplicities[multiplicities.size() * 95 / 100] << " "
             << multiplicities.back() << "\n";
        return 0;
    }

    if (op == "sample_audit") {
        auto seq = lines(ref, true);
        if (seq.size() != labels.size()) throw runtime_error("record count mismatch");
        unordered_map<U, U> want;
        want.reserve(queries.size() * 2 + 16384);
        for (const auto& q : queries) {
            U k = code(q);
            want.try_emplace(k, 0);
            want.try_emplace(rev(k), 0);
        }
        vector<string> absent_qs;
        for (U j = 0; absent_qs.size() < 4096; ++j) {
            U k = mix(j + 0x9e3779b9u) & 0x3fffffff;
            if (!want.count(k) && !want.count(rev(k))) {
                want.try_emplace(k, 0);
                want.try_emplace(rev(k), 0);
                absent_qs.push_back(spelling(k));
            }
        }
        for (const auto& s : seq) {
            U key = 0;
            for (size_t i = 0; i < s.size(); ++i) {
                key = ((key << 2) | base4(s[i])) & 0x3fffffff;
                if (i >= 14) {
                    auto it = want.find(key);
                    if (it != want.end()) ++it->second;
                }
            }
        }
        auto check_s = [&](const string& q) {
            locate(q);
            U key = code(q), back = rev(key);
            V exp = V(want[key]) + want[back];
            if (hit_len != exp) throw runtime_error("sample_audit mult mismatch on " + q);
            string reverse = rc(q);
            for (size_t i = 0; i < hit_len; ++i) {
                auto h = hit_ptr[i];
                const auto& s = seq.at(h[0]);
                if ((i && !(hit_ptr[i - 1] < h)) || h[2] > 1 || V(h[1]) + 15 > s.size() ||
                    s.compare(h[1], 15, h[2] ? reverse : q) != 0)
                    throw runtime_error("sample_audit tuple mismatch on " + q);
            }
            return hit_len;
        };
        V q_hits = 0, abs_true = 0, abs_hits = 0;
        for (const auto& q : queries) q_hits += check_s(q);
        for (const auto& q : absent_qs) {
            U k = code(q);
            if (want[k] == 0 && want[rev(k)] == 0) {
                ++abs_true;
                abs_hits += check_s(q);
            }
        }
        cout << "SAMPLE_AUDIT_PASS queries=" << queries.size() << " q_hits=" << q_hits
             << " absent_checked=" << abs_true << " absent_hits=" << abs_hits << "\n";
        return 0;
    }

    if (op == "time_count") {
        V total = 0, hash = 0;
        t = now();
        for (const auto& q : queries) {
            V cnt = 0;
            if (mv) {
                cnt = mv->count(q) + mv->count(rc(q));
            } else if (is_pf_dense) {
                cnt = dense_count(pf, q.data());
            } else if (is_pf_wm) {
                locate_raw(q);
                cnt = hit_len;
            } else {
                U key = code(q);
                cnt = idx.count_origins(key) + idx.count_origins(rev(key));
            }
            total += cnt;
            hash = hash * 31 + cnt;
        }
        cout << setprecision(12) << load_s << " " << now() - t << " " << total << " " << hash << "\n";
        return 0;
    }

    if (op == "time_nosort") {
        auto smix64 = [](V x) -> V {
            x += 0x9e3779b97f4a7c15ULL;
            x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
            x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
            return x ^ (x >> 31);
        };
        V total = 0, hsum = 0, hxor = 0;
        t = now();
        for (const auto& q : queries) {
            locate_raw(q);
            total += hit_len;
            V qs = 0, qx = 0;
            for (size_t i = 0; i < hit_len; ++i) {
                auto h = hit_ptr[i];
                V z = smix64((V(h[0]) << 33) | (V(h[1]) << 1) | V(h[2]));
                qs += z;
                qx ^= z;
            }
            hsum = hsum * 31 + qs + hit_len;
            hxor ^= smix64(qx + hit_len);
        }
        cout << setprecision(12) << load_s << " " << now() - t << " " << total << " " << (hsum ^ hxor) << "\n";
        return 0;
    }

    if (op != "time") return 2;
    V total = 0, hash = 0;
    t = now();
    for (auto& q : queries) {
        locate(q);
        total += hit_len;
        hash = hash * 31 + hit_len;
        for (size_t i = 0; i < hit_len; ++i) {
            auto h = hit_ptr[i];
            hash = hash * 1099511628211ULL + (V(h[0]) << 33) + (V(h[1]) << 1) + h[2];
        }
    }
    cout << setprecision(12) << load_s << " " << now() - t << " " << total << " " << hash << "\n";
}
