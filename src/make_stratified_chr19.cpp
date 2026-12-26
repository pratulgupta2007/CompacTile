// Stratified query generator: samples deterministic 31-mers from FASTA and buckets them by exact occ count
#include "compactile.hpp"
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

using namespace std;
using namespace compactile;

int main(int argc, char** argv) {
    if (argc < 5) {
        cerr << "usage: make_stratified <idx.tlv8> <in.fa> <out_prefix> <n_per_stratum=10000>\n";
        return 2;
    }
    CompacTile idx;
    idx.load(argv[1]);
    const U32 k = idx.cfg.k_min;
    const size_t target = stoull(argv[4]);

    // Stream FASTA into candidate 31-mers sampled uniformly along all sequences
    mt19937_64 rng(20261223ULL);
    vector<string> b[4]; // 0: [1,50], 1: [51,600] (single-copy conserved), 2: [601,10000], 3: >10000
    for (int i = 0; i < 4; ++i) b[i].reserve(target);

    ifstream in(argv[2]);
    if (!in) throw runtime_error("cannot open fasta");
    string ln, seq;
    auto process_seq = [&]() {
        if (seq.size() < k) return;
        // Sample ~800 random positions per haplotype sequence (442 * 800 = 353k candidates!)
        for (int t = 0; t < 1500; ++t) {
            if (b[0].size() >= target && b[1].size() >= target && b[2].size() >= target && b[3].size() >= target) return;
            size_t p = rng() % (seq.size() - k + 1);
            U64 w = 0;
            bool ok = true;
            for (U32 j = 0; j < k; ++j) {
                int c = base4_safe(seq[p + j]);
                if (c < 0) { ok = false; break; }
                w = (w << 2) | U64(c);
            }
            if (!ok) continue;
            U64 cnt = idx.count_both(w);
            int bi = (cnt <= 50) ? 0 : (cnt <= 600) ? 1 : (cnt <= 10000) ? 2 : 3;
            if (b[bi].size() < target) {
                string s = seq.substr(p, k);
                for (char& ch : s) if (ch >= 'a' && ch <= 'z') ch = char(ch - 'a' + 'A');
                b[bi].push_back(move(s));
            }
        }
    };
    while (getline(in, ln)) {
        if (!ln.empty() && ln.back() == '\r') ln.pop_back();
        if (ln.empty()) continue;
        if (ln[0] == '>') { process_seq(); seq.clear(); }
        else seq += ln;
    }
    process_seq();

    const char* names[4] = {"s1_rare_1_50", "s2_singlecopy_51_600", "s3_mod_601_10k", "s4_sat_gt10k"};
    string pref = argv[3];
    for (int i = 0; i < 4; ++i) {
        ofstream o(pref + "_" + names[i] + ".q");
        for (const auto& q : b[i]) o << q << "\n";
        cout << "STRATUM " << names[i] << " count=" << b[i].size() << "\n";
    }
    return 0;
}
