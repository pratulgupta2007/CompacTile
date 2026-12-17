#include "index.inc"
#include "move_t1k_api.hpp"

struct Event { U key, n; uint8_t k, strand, valid, use; };
static_assert(sizeof(Event) == 12);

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

int main(int argc, char** argv) {
    if (argc != 6) throw runtime_error("usage: replay <audit|time> <mode> <index_path> <meta_path> <donor_dir>");
    string op = argv[1], mode = argv[2], idx_path = argv[3], meta_path = argv[4], donor_dir = argv[5];
    bool audit = (op == "audit");
    if (!audit && op != "time") return 2;

    double t = now();
    Index tile;
    unique_ptr<MoveT1KBackend> mv;
    bool use_move = false;
    if (mode == "move_rlzsa") {
        use_move = true;
        mv.reset(open_move_t1k("rlz", idx_path));
    } else if (mode == "move_move") {
        use_move = true;
        mv.reset(open_move_t1k("move", idx_path));
    } else if (mode == "tile_content" || mode == "tile_regular") {
        tile.load(idx_path);
        int want_rule = (mode == "tile_regular") ? 1 : 0;
        if (tile.seed_length != 11 || tile.rule != want_rule)
            throw runtime_error("tile index rule mismatch");
    } else {
        throw runtime_error("unknown mode: " + mode);
    }

    ifstream mf(meta_path, ios::binary);
    mf.exceptions(ios::badbit | ios::failbit);
    U magic = 0, expected_records = 0;
    V expected_hash = 0;
    get(mf, magic);
    if (magic != 0x54314b4d) throw runtime_error("bad slim meta magic");
    get(mf, expected_records);
    get(mf, expected_hash);
    vector<array<U, 2>> mapping;
    array<vector<array<U, 2>>, 4> homo;
    take(mf, mapping);
    for (int b = 0; b < 4; ++b) take(mf, homo[b]);
    mf.close();
    double load_s = now() - t;

    ifstream ef(donor_dir + "/events.bin", ios::binary | ios::ate);
    ef.exceptions(ios::badbit | ios::failbit);
    size_t len = size_t(ef.tellg());
    if (len % 12) throw runtime_error("truncated events trace");
    vector<Event> events(len / 12);
    ef.seekg(0);
    ef.read((char*)events.data(), len);
    ef.close();

    unordered_map<U, vector<V>> truth;
    ifstream dict;
    if (audit) {
        dict.open(donor_dir + "/dict.bin", ios::binary);
        dict.exceptions(ios::badbit | ios::failbit);
    }

    vector<Hit> hits;
    V hash = 0, used = 0, entries = 0;
    t = now();
    for (const auto& ev : events) {
        if (ev.k != 11 || ev.strand > 1 || ev.valid > 1 || ev.use > 1)
            throw runtime_error("bad event record");
        U n = 0, base = 0;
        bool hm = false;
        if (ev.valid) {
            hm = is_homo(ev.key, base);
            if (hm) n = U(homo[base].size());
            else if (use_move) n = U(mv->count(spelling11(ev.key)));
            else n = U(tile.count_origins(ev.key));
        }
        if (n != ev.n)
            throw runtime_error("count mismatch on key " + to_string(ev.key) + ": got " + to_string(n) + " expected " + to_string(ev.n));
        hash = hash * 31 + n;
        if (!ev.use) continue;
        if (!n) throw runtime_error("empty used list");
        ++used;

        const vector<V>* expected = nullptr;
        if (audit) {
            auto [it, fresh] = truth.try_emplace(ev.key);
            if (fresh) {
                it->second.resize(n);
                dict.read((char*)it->second.data(), 8ULL * n);
            }
            expected = &it->second;
        }

        if (hm) {
            const auto& hv = homo[base];
            if (hv.size() != n) throw runtime_error("homo list size mismatch");
            for (U j = 0; j < n; ++j) {
                V v = (V(hv[j][0]) << 32) | hv[j][1];
                if (audit && (*expected)[j] != v) throw runtime_error("homo position mismatch");
                hash = hash * 1099511628211ULL + v;
            }
            entries += n;
        } else {
            hits.clear();
            if (use_move) mv->locate(spelling11(ev.key), hits);
            else tile.find(ev.key, 0, hits);
            if (hits.size() != n) throw runtime_error("list length mismatch");
            for (auto& h : hits) {
                auto o = mapping[h[0]];
                h[0] = o[0];
                h[1] += o[1];
            }
            order_hits(hits);
            for (U j = 0; j < n; ++j) {
                V v = (V(hits[j][0]) << 32) | hits[j][1];
                if (audit && (*expected)[j] != v) throw runtime_error("position mismatch");
                hash = hash * 1099511628211ULL + v;
            }
            entries += n;
        }
    }
    double replay_s = now() - t;
    if (audit) {
        dict.exceptions(ios::badbit);
        if (dict.peek() != EOF) throw runtime_error("unconsumed dictionary");
    }
    cout << setprecision(12) << load_s << " " << replay_s << " " << events.size() << " "
         << used << " " << entries << " " << hash << "\n";
    return 0;
}
