#pragma once
#include "index.inc"
#include "KmerCode.hpp"
#include "SimpleVector.hpp"
#include "move_t1k_api.hpp"

struct _indexInfo { index_t idx, offset; };

class KmerIndex {
    Index tile;
    unique_ptr<MoveT1KBackend> mv;
    bool use_move = false;
    U expected_records = 0;
    V expected_hash = 0;
    V running_hash = 14695981039346656037ULL;
    vector<array<U, 2>> mapping;
    array<vector<array<U, 2>>, 4> homo;
    vector<Hit> hits;
    SimpleVector<_indexInfo> result;
    size_t accepted = 0;
    bool loaded = false, verified = false;

    static void fnv_bytes(V& h, const void* data, size_t n) {
        const auto* p = static_cast<const uint8_t*>(data);
        for (size_t i = 0; i < n; ++i) {
            h ^= p[i];
            h *= 1099511628211ULL;
        }
    }

    void load() {
        const char* mode_env = getenv("T1K_PROVIDER_MODE");
        const char* idx_env = getenv("T1K_PROVIDER_INDEX");
        const char* meta_env = getenv("T1K_PROVIDER_META");
        if (!mode_env || !idx_env || !meta_env)
            throw runtime_error("missing T1K_PROVIDER_{MODE,INDEX,META}");
        string mode(mode_env);
        if (mode == "move_rlzsa") {
            use_move = true;
            mv.reset(open_move_t1k("rlz", idx_env));
        } else if (mode == "move_move") {
            use_move = true;
            mv.reset(open_move_t1k("move", idx_env));
        } else if (mode == "tile_content" || mode == "tile_regular") {
            use_move = false;
            tile.load(idx_env);
            int want_rule = (mode == "tile_regular") ? 1 : 0;
            if (tile.seed_length != 11 || tile.rule != want_rule)
                throw runtime_error("tile index mismatch for mode " + mode);
        } else {
            throw runtime_error("unknown T1K_PROVIDER_MODE: " + mode);
        }
        ifstream f(meta_env, ios::binary);
        f.exceptions(ios::badbit | ios::failbit);
        U magic = 0;
        get(f, magic);
        if (magic != 0x54314b4d) throw runtime_error("bad slim meta magic");
        get(f, expected_records);
        get(f, expected_hash);
        take(f, mapping);
        for (int b = 0; b < 4; ++b) take(f, homo[b]);
        loaded = true;
    }

    void ensure_verified() {
        if (verified) return;
        if (!loaded || accepted != expected_records || running_hash != expected_hash)
            throw runtime_error("reference stream mismatch against slim metadata");
        verified = true;
    }

    static bool is_homo(U key, U& base) {
        base = key & 3u;
        return key == base * (((1u << 22) - 1u) / 3u);
    }

    static string spelling11(U key) {
        string q(11, 'A');
        for (int j = 10; j >= 0; --j) {
            q[j] = "ACGT"[key & 3u];
            key >>= 2;
        }
        return q;
    }

public:
    void Clear() {
        tile = Index{};
        mv.reset();
        mapping.clear();
        for (auto& v : homo) v.clear();
        accepted = 0;
        running_hash = 14695981039346656037ULL;
        loaded = false;
        verified = false;
    }

    void BuildIndexFromRead(KmerCode& word, char* seq, int len, int id, int shift = 0) {
        if (!loaded) load();
        if (verified || shift || word.GetKmerLength() != 11 || id != int(accepted) || len < 0)
            throw runtime_error("caller/reference contract mismatch");
        U uid = U(id), ulen = U(len);
        fnv_bytes(running_hash, &uid, sizeof(uid));
        fnv_bytes(running_hash, &ulen, sizeof(ulen));
        fnv_bytes(running_hash, seq, size_t(len));
        ++accepted;
    }

    int Count(KmerCode& w) {
        ensure_verified();
        if (w.GetKmerLength() != 11) throw runtime_error("unexpected k in Count");
        if (!w.IsValid()) return 0;
        U key = U(w.GetCode()), base = 0;
        if (is_homo(key, base)) return int(homo[base].size());
        if (use_move) return int(mv->count(spelling11(key)));
        return int(tile.count_origins(key));
    }

    SimpleVector<_indexInfo>* Positions(KmerCode& word, int n) {
        ensure_verified();
        result.Clear();
        if (!n) return &result;
        U key = U(word.GetCode()), base = 0;
        if (is_homo(key, base)) {
            const auto& hv = homo[base];
            if (int(hv.size()) != n)
                throw runtime_error("homopolymer count/position mismatch");
            for (const auto& p : hv) {
                _indexInfo v{index_t(p[0]), index_t(p[1])};
                result.PushBack(v);
            }
            return &result;
        }
        hits.clear();
        if (use_move) {
            mv->locate(spelling11(key), hits);
        } else {
            tile.find(key, 0, hits);
        }
        for (auto& h : hits) {
            auto o = mapping[h[0]];
            h[0] = o[0];
            h[1] += o[1];
        }
        order_hits(hits);
        for (const auto& h : hits) {
            _indexInfo v{index_t(h[0]), index_t(h[1])};
            result.PushBack(v);
        }
        if (result.Size() != n)
            throw runtime_error("position count mismatch " + to_string(key) +
                                " observed " + to_string(result.Size()) +
                                " expected " + to_string(n));
        return &result;
    }
};
