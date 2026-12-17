#include "index.inc"
#include "move_t1k_api.hpp"
#include "KmerCode.hpp"
#include "defs.h"

signed char nucToNum[26] = {0,-1,1,-1,-1,-1,2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,3,-1,-1,-1,-1,-1,-1};
char numToNuc[4] = {'A','C','G','T'};

static void fnv_bytes(V& h, const void* data, size_t n) {
    const auto* p = static_cast<const uint8_t*>(data);
    for (size_t i = 0; i < n; ++i) {
        h ^= p[i];
        h *= 1099511628211ULL;
    }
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

struct ParsedAccepted {
    U n_records = 0;
    V stream_hash = 14695981039346656037ULL;
    vector<U> truth_counts;
    vector<string> runs;
    vector<array<U, 2>> mapping;
    array<vector<array<U, 2>>, 4> homo;
};

ParsedAccepted parse_accepted(const string& path) {
    ParsedAccepted out;
    out.truth_counts.assign(1u << 22, 0);
    ifstream input(path);
    if (!input) throw runtime_error("cannot open accepted: " + path);
    string line;
    while (getline(input, line)) {
        size_t sep = line.find(' ');
        if (sep == string::npos) throw runtime_error("malformed accepted line");
        U id = stoul(line.substr(0, sep));
        string s = line.substr(sep + 1);
        if (!s.empty() && s.back() == '\r') s.pop_back();
        if (id != out.n_records || s.find_first_not_of("ACGTN") != string::npos)
            throw runtime_error("accepted order or alphabet");
        U len = U(s.size());
        fnv_bytes(out.stream_hash, &id, sizeof(id));
        fnv_bytes(out.stream_hash, &len, sizeof(len));
        fnv_bytes(out.stream_hash, s.data(), s.size());
        ++out.n_records;

        KmerCode word(11), prev(11);
        for (size_t i = 0; i < s.size(); ++i) {
            word.Append(s[i]);
            if (i < 10) continue;
            if (word.IsValid() && (i == 11 || !word.IsEqual(prev))) {
                U kcode = U(word.GetCode());
                ++out.truth_counts.at(kcode);
                U base = 0;
                if (is_homo(kcode, base)) {
                    out.homo[base].push_back({id, U(i - 10)});
                }
            }
            prev = word;
        }
        for (size_t a = 0; (a = s.find_first_of("ACGT", a)) != string::npos;) {
            size_t b = s.find_first_not_of("ACGT", a);
            if (b == string::npos) b = s.size();
            if (b - a >= 11) {
                out.runs.push_back(s.substr(a, b - a));
                out.mapping.push_back({id, U(a)});
            }
            a = b;
        }
    }
    for (int b = 0; b < 4; ++b) sort(out.homo[b].begin(), out.homo[b].end());
    return out;
}

void write_slim_meta(const string& meta_path, const ParsedAccepted& pa) {
    ofstream f(meta_path, ios::binary);
    f.exceptions(ios::badbit | ios::failbit);
    U magic = 0x54314b4d;
    put(f, magic);
    put(f, pa.n_records);
    put(f, pa.stream_hash);
    dump(f, pa.mapping);
    for (int b = 0; b < 4; ++b) dump(f, pa.homo[b]);
}

int main(int argc, char** argv) {
    if (argc != 4) throw runtime_error("usage: build_t1k_assets <mode> <out_path> <accepted.txt>");
    string mode = argv[1], out_path = argv[2], acc_path = argv[3];
    auto pa = parse_accepted(acc_path);

    if (mode == "meta") {
        write_slim_meta(out_path, pa);
        cout << "meta_bytes=" << filesystem::file_size(out_path)
             << " records=" << pa.n_records << " runs=" << pa.runs.size()
             << " homo=" << (pa.homo[0].size() + pa.homo[1].size() + pa.homo[2].size() + pa.homo[3].size()) << "\n";
        return 0;
    }
    if (mode == "tile_content" || mode == "tile_regular") {
        Index idx;
        idx.rule = (mode == "tile_regular") ? 1 : 0;
        idx.stride = 20;
        idx.window = 4;
        idx.layout = 2;
        idx.seed_length = 11;
        idx.minimum = 32;
        idx.modulus = 16;
        idx.maximum = 256;
        idx.build(pa.runs);
        idx.compress();
        idx.group_direct();
        idx.save(out_path);
        cout << "tiles=" << idx.valid_starts.size()
             << " origins=" << (idx.origins_begin.empty() ? 0 : idx.origins_begin.back())
             << " heavy=" << idx.heavy.size()
             << " bytes=" << filesystem::file_size(out_path) << "\n";
        return 0;
    }
    if (mode == "move_rlzsa") {
        build_move_t1k("rlz", out_path, pa.runs);
        cout << "bytes=" << (filesystem::file_size(out_path) + filesystem::file_size(out_path + ".bounds")) << "\n";
        return 0;
    }
    if (mode == "move_move") {
        build_move_t1k("move", out_path, pa.runs);
        cout << "bytes=" << (filesystem::file_size(out_path) + filesystem::file_size(out_path + ".bounds")) << "\n";
        return 0;
    }
    if (mode == "verify_all_4m") {
        // out_path is directory containing content.idx, regular.idx, move_rlzsa.idx, move_move.idx
        Index tc, tr;
        tc.load(out_path + "/content.idx");
        tr.load(out_path + "/regular.idx");
        unique_ptr<MoveT1KBackend> m_rlz(open_move_t1k("rlz", out_path + "/move_rlzsa.idx"));
        unique_ptr<MoveT1KBackend> m_mov(open_move_t1k("move", out_path + "/move_move.idx"));
        for (U k = 0; k < (1u << 22); ++k) {
            U truth = pa.truth_counts[k], base = 0;
            if (is_homo(k, base)) {
                if (pa.homo[base].size() != truth)
                    throw runtime_error("homo mismatch on " + to_string(k));
            } else {
                string q = spelling11(k);
                if (tc.count_origins(k) != truth) throw runtime_error("content count mismatch on " + to_string(k));
                if (tr.count_origins(k) != truth) throw runtime_error("regular count mismatch on " + to_string(k));
                if (m_rlz->count(q) != truth) throw runtime_error("rlzsa count mismatch on " + to_string(k));
                if (m_mov->count(q) != truth) throw runtime_error("move count mismatch on " + to_string(k));
            }
        }
        cout << "VERIFIED_ALL_4194304_11MERS_EXACT\n";
        return 0;
    }
    throw runtime_error("unknown mode: " + mode);
}
