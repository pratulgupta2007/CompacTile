#include "index.inc"

// Builds an Index using explicit per-sequence cut lists (from JSON/text cut file) or rule=0 (CDC) or rule=0-encoded sequence-regular cuts,
// so ALL arms use the exact same origin encoder (rule=0 bit-packed (run_id, offset)), minimizer (window=4), and promotion (>64) codec!
struct CustomCutIndex : Index {
    void build_with_cuts(const vector<string>& ref, const vector<vector<U>>& cuts_per_seq) {
        if (ref.size() != cuts_per_seq.size()) throw runtime_error("cut list count mismatch");
        rule = 0; // force identical bit-packed (run_id, offset) origin codec across all arms!
        map<pair<U, string>, U> ids;
        for (U h = 0; h < ref.size(); ++h) {
            const auto& s = ref[h];
            const auto& cuts = cuts_per_seq[h];
            if (cuts.empty() || cuts.back() != s.size())
                throw runtime_error("cuts must end at sequence length");
            U start = 0;
            for (U end : cuts) {
                if (end <= start || end > s.size())
                    throw runtime_error("non-monotonic cut boundary");
                U n = end - start;
                if (n > 1020) throw runtime_error("interval exceeds 10-bit pos safety bound");
                string ctx = s.substr(start, n + seed_length - 1);
                auto [it, added] = ids.try_emplace({n, ctx}, U(tiles.size()));
                if (added) tiles.push_back({move(ctx), n, {}});
                tiles[it->second].occ.push_back({h, start});
                start = end;
            }
        }
        ids.clear();
        make_postings();
        encode_origins();
    }
};

string spelling15(U word) {
    string s(15, 'A');
    for (int i = 14; i >= 0; --i) {
        s[i] = "ACGT"[word & 3];
        word >>= 2;
    }
    return s;
}

int main(int argc, char** argv) {
    if (argc != 6) throw runtime_error("usage: build_maf_control <ref.fa> <cuts_or_mode> <out.idx> <queries> <ids>");
    string ref_path = argv[1], mode = argv[2], out_path = argv[3], q_path = argv[4], ids_path = argv[5];
    auto seq = lines(ref_path, true);
    auto labels = lines(ids_path);
    if (seq.size() != labels.size()) throw runtime_error("seq/ids mismatch");

    CustomCutIndex idx;
    idx.seed_length = 15;
    idx.window = 4;
    idx.layout = 2;
    idx.minimum = 32;
    idx.modulus = 16;
    idx.maximum = 256;

    if (mode == "cdc") {
        idx.rule = 0;
        idx.build(seq);
    } else if (mode.rfind("seq_reg_", 0) == 0) {
        U w = stoul(mode.substr(8));
        vector<vector<U>> cuts(seq.size());
        for (size_t i = 0; i < seq.size(); ++i) {
            U L = U(seq[i].size());
            for (U c = w; c < L; c += w) cuts[i].push_back(c);
            cuts[i].push_back(L);
        }
        idx.build_with_cuts(seq, cuts);
    } else {
        // mode is path to cuts file: one line per sequence, space-separated sorted positive end offsets ending in seq.size()
        auto cut_lines = lines(mode);
        if (cut_lines.size() != seq.size()) throw runtime_error("cut file line count mismatch");
        vector<vector<U>> cuts(seq.size());
        for (size_t i = 0; i < seq.size(); ++i) {
            size_t pos = 0;
            const string& ln = cut_lines[i];
            while (pos < ln.size()) {
                while (pos < ln.size() && ln[pos] == ' ') ++pos;
                if (pos >= ln.size()) break;
                size_t nxt = ln.find(' ', pos);
                cuts[i].push_back(stoul(ln.substr(pos, nxt - pos)));
                if (nxt == string::npos) break;
                pos = nxt + 1;
            }
        }
        idx.build_with_cuts(seq, cuts);
    }

    idx.compress();
    idx.group_direct();
    idx.save(out_path);
    {
        ofstream out(out_path, ios::binary | ios::app);
        put(out, idx.seed_length);
        vector<array<U, 2>> origin;
        for (U i = 0; i < seq.size(); ++i) origin.push_back({i, 0});
        dump(out, origin);
    }

    // Reload and exhaustively audit every present oriented 15-mer, 4096 absent 15-mers, and donor queries!
    Index reloaded;
    reloaded.load(out_path);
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
    vector<Hit> hits;
    auto locate = [&](const string& q) {
        hits.clear();
        U key = code(q);
        reloaded.find(key, 0, hits);
        reloaded.find(rev(key), 1, hits);
        order_hits(hits);
    };
    auto check = [&](const string& q) {
        locate(q);
        U key = code(q), back = rev(key);
        auto cfn = [&](U v) { auto it = counts.find(v); return it == counts.end() ? 0u : it->second; };
        if (hits.size() != V(cfn(key)) + cfn(back)) throw runtime_error("audit multiplicity mismatch");
        string reverse = rc(q);
        for (size_t i = 0; i < hits.size(); ++i) {
            auto h = hits[i];
            const auto& s = seq.at(h[0]);
            if ((i && !(hits[i - 1] < h)) || h[2] > 1 || V(h[1]) + 15 > s.size() ||
                s.compare(h[1], 15, h[2] ? reverse : q) != 0)
                throw runtime_error("audit tuple mismatch");
        }
        return hits.size();
    };
    V total_ref = 0, total_donor = 0;
    for (auto& kv : counts) total_ref += check(spelling15(kv.first));
    U absent = 0;
    for (U j = 0; absent < 4096; ++j) {
        U k = mix(j) & 0x3fffffff;
        if (!counts.count(k)) { check(spelling15(k)); ++absent; }
    }
    auto queries = lines(q_path);
    V digest = 0;
    for (auto& q : queries) {
        locate(q);
        total_donor += hits.size();
        digest = digest * 31 + hits.size();
        for (auto h : hits)
            digest = digest * 1099511628211ULL + (V(h[0]) << 33) + (V(h[1]) << 1) + h[2];
    }

    V direct_b = 8 + 8 * idx.direct.size();
    if (!idx.group_keys.empty())
        direct_b = 24 + 4 * (idx.group_keys.size() + idx.group_starts.size() + idx.group_addresses.size());
    V heavy_b = 8 + 4 * idx.heavy.size();
    V light_b = 24 + 8 * (idx.lows.words.size() + idx.addresses.words.size());
    light_b += idx.packed_directory ? 12 + 8 * idx.counts_for_disk().words.size() : 8 + 4 * idx.offsets.size();
    light_b += (idx.packed_directory || idx.light_pos_bits != 10) ? 1 : 0;
    V file_b = filesystem::file_size(out_path);
    V ids_b = filesystem::file_size(ids_path);

    cout << idx.valid_starts.size() << ","
         << (idx.origins_begin.empty() ? 0 : idx.origins_begin.back()) << ","
         << idx.heavy.size() << ","
         << (direct_b + heavy_b) << ","
         << light_b << ","
         << (file_b - direct_b - heavy_b - light_b) << ","
         << (file_b + ids_b) << ","
         << total_ref << ","
         << total_donor << ","
         << digest << "\n";
    return 0;
}
