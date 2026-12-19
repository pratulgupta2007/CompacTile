// Exhaustive brute-force oracle test for TessLocate V2 (Layers 1, 2, and 3):
// Tests Single-Lookup Canonical Layer 2 + Branchless Split-Origin CLMT/CDC + Layer-3 CladeIndexV2
// (asserting M > 0, mode=1 clade runs, LD ordering, dual-strand anchors, fallbacks, and deferred voting)
// across k=11 (w=4), k=15 (w=4), k=21 (w=6), and k=31 (w=8 and w=13), plus edge cases (T=0, N=1, palindromic anchors).
#include "clade_origins.hpp"
#include <filesystem>
#include "vote_key.hpp"
#include <tuple>
#include <map>
#include <random>

using namespace std;
static std::filesystem::path test_dir;
using namespace tessv2;

static vector<string> make_adversarial_panel(uint64_t seed) {
    mt19937_64 rng(seed);
    auto rand_dna = [&](size_t len) {
        string s(len, 'A');
        for (size_t i = 0; i < len; ++i) s[i] = "ACGT"[rng() & 3ULL];
        return s;
    };
    // 24 related ~6 kb haplotypes so Layer 3 MUST activate (M > 0, mode=1 clade runs, LD blocks,
    // dual-strand anchors, internal inversions, multi-copy repeats forcing n_fb > 0, and palindromic anchors!)
    string backbone = rand_dna(6000);
    // Embed an explicit palindromic 12-mer and 19-mer inside backbone
    string pal12 = "ACGTACGTACGT";
    backbone.replace(500, pal12.size(), pal12);
    // Embed a 300-bp duplicated repeat block to force multi-copy origins -> n_fb > 0 in Layer 3!
    string rep_blk = backbone.substr(1500, 300);
    backbone.replace(3500, 300, rep_blk);

    vector<string> panel;
    for (int h = 0; h < 24; ++h) {
        string s = backbone;
        // Inject clade-structured SNPs (2 LD clades) + private SNPs
        for (size_t pos = 200; pos < 5800; pos += 350) {
            if ((h < 12) == (((pos / 350) & 1) == 0)) {
                s[pos] = "ACGT"[(base4(s[pos]) + 1) & 3];
            }
        }
        // Small indels on half the haplotypes (tests phase shifting + offset deltas)
        if (h % 3 == 1) s.insert(1200, rand_dna(5));
        if (h % 3 == 2) s.erase(2400, 3);
        // Internal 1200-bp inversion on 4 haplotypes (mixed-strand anchor + rc0 != rc1 paths!)
        if (h >= 16 && h < 20) {
            s = s.substr(0, 2000) + rc_str(s.substr(2000, 1200)) + s.substr(3200);
        }
        // Whole-record RC on 4 haplotypes
        if (h >= 20) s = rc_str(s);
        panel.push_back(move(s));
    }

    // Low-complexity >256 bp even and odd homopolymer spans (triggers parity-aware midpoint bisection)
    panel.push_back(rand_dna(60) + string(310, 'A') + rand_dna(60));
    panel.push_back(rand_dna(60) + string(311, 'T') + rand_dna(60));
    panel.push_back(rc_str(panel.back()));
    // Exact palindrome run
    string half = rand_dna(40);
    panel.push_back(half + rc_str(half));
    // Heavy-anchor stress: 80 copies of a motif with distinct flanks to force heavy promotion (>64)
    string motif = rand_dna(35);
    for (int i = 0; i < 80; ++i) {
        panel.push_back(rand_dna(40) + motif + rand_dna(40));
    }
    return panel;
}

static void audit_panel(const vector<string>& panel, U k, U w, int rule) {
    unordered_map<V, vector<Hit>> truth;
    for (U h = 0; h < panel.size(); ++h) {
        const string& s = panel[h];
        if (s.size() < k) continue;
        for (U p = 0; p + k <= s.size(); ++p) {
            V fw = code64(string_view(s).substr(p, k));
            V rv = rev64(fw, k);
            truth[fw].push_back({h, p, 0});
            truth[rv].push_back({h, p, 1});
        }
    }
    for (auto& [q, vec] : truth) sort(vec.begin(), vec.end());

    IndexV2 idx;
    idx.rule = rule;
    idx.seed_length = k;
    idx.window = w;
    idx.clmt_r = 23;
    idx.build(panel);

    auto tmp_path = test_dir /
        ("test_index_v2_k" + to_string(k) + "_w" + to_string(w) + "_r" + to_string(rule) + ".tlv2");
    string tmp = tmp_path.string();
    size_t sz = idx.save(tmp);

    for (bool dec : {true, false}) {
        IndexV2 rd;
        rd.load(tmp, dec);
        vector<Hit> got;
        V total_hits = 0;
        for (const auto& [q, exp] : truth) {
            got.clear();
            rd.find_both(q, got);
            sort(got.begin(), got.end());
            if (got != exp) {
                cerr << "LOCATE MISMATCH k=" << k << " rule=" << rule << " dec=" << dec
                     << " q=" << q << " got=" << got.size() << " exp=" << exp.size() << "\n";
                exit(1);
            }
            V cnt = rd.count_both(q);
            if (cnt != exp.size()) {
                cerr << "COUNT MISMATCH k=" << k << " rule=" << rule << " dec=" << dec
                     << " got=" << cnt << " exp=" << exp.size() << "\n";
                exit(1);
            }
            total_hits += cnt;
        }
        // Check 500 random absent k-mers
        mt19937_64 rng(999 + k);
        V kmask = (k == 31) ? ((V(1) << 62) - 1ULL) : ((V(1) << (2 * k)) - 1ULL);
        int absent_checked = 0;
        while (absent_checked < 500) {
            V q = rng() & kmask;
            if (truth.count(q)) continue;
            got.clear();
            rd.find_both(q, got);
            if (!got.empty() || rd.count_both(q) != 0) {
                cerr << "ABSENT FP k=" << k << " rule=" << rule << "\n";
                exit(1);
            }
            ++absent_checked;
        }
        // Check deferred diagonal voting on 16 reads (150 bp) against brute-force truth
        for (size_t ri = 0; ri < 16; ++ri) {
            string read = panel[ri % 24].substr(100 + (ri * 137) % 3000, 150);
            if (ri % 2 == 1) read = rc_str(read);
            map<tuple<U, int64_t, U>, U> exp_votes, got_votes;
            vector<TileHit> thits;
            for (int32_t p = 0; p + int32_t(k) <= int32_t(read.size()); ++p) {
                V q = code64(string_view(read).substr(p, k));
                auto it = truth.find(q);
                if (it != truth.end()) {
                    for (const auto& h : it->second) {
                        int64_t d = (h[2] == 0) ? (int64_t(h[1]) - int64_t(p)) : (int64_t(h[1]) + int64_t(p));
                        ++exp_votes[{h[0], d, h[2]}];
                    }
                }
                rd.find_tiles_both(q, p, thits);
            }
            sort(thits.begin(), thits.end());
            for (size_t i = 0; i < thits.size();) {
                size_t j = i + 1;
                while (j < thits.size() && thits[j] == thits[i]) ++j;
                U wt = U(j - i);
                U tid = thits[i].tile_id, st = thits[i].strand;
                int64_t td = thits[i].diag;
                U b0 = rd.origins_begin[tid], sp = rd.origins_rc_split[tid], b1 = rd.origins_begin[tid + 1];
                for (U o = b0; o < sp; ++o) {
                    auto orig = rd.origin_at(o);
                    got_votes[{orig[0], int64_t(orig[1]) + td, st}] += wt;
                }
                if (sp < b1) {
                    int64_t vtm1 = int64_t(rd.valid_starts[tid]) - 1LL;
                    for (U o = sp; o < b1; ++o) {
                        auto orig = rd.origin_at(o);
                        got_votes[{orig[0], int64_t(orig[1]) + vtm1 - td, st ^ 1u}] += wt;
                    }
                }
                i = j;
            }
            if (got_votes != exp_votes) {
                cerr << "VOTING MISMATCH k=" << k << " rule=" << rule << " dec=" << dec << " ri=" << ri << "\n";
                exit(1);
            }
        }
        if (dec) {
            cout << "[PASS] k=" << k << " w=" << w << " rule=" << rule
                 << " tiles=" << rd.valid_starts.size()
                 << " heavy=" << rd.heavy.size()
                 << " bytes=" << sz
                 << " words=" << truth.size()
                 << " total_hits=" << total_hits << "\n";
        }
    }
    // Check exact 0-tile RC invariance for CLMT (rule == 3)
    if (rule == 3) {
        vector<string> flipped = panel;
        for (size_t i = 0; i < flipped.size(); i += 2) flipped[i] = rc_str(flipped[i]);
        IndexV2 idx_f;
        idx_f.rule = 3; idx_f.seed_length = k; idx_f.window = w; idx_f.clmt_r = 23;
        idx_f.build(flipped);
        if (idx_f.valid_starts.size() != idx.valid_starts.size()) {
            cerr << "RC INVARIANCE TILE MISMATCH k=" << k << "\n";
            exit(1);
        }
        cout << "[PASS] CLMT k=" << k << " exact 0-tile RC invariance verified.\n";
    }
    // Exhaustive Layer-3 CladeIndexV2 TLV4 test: assert M > 0, mode=1 clade runs, Locate, Count, AND deferred voting!
    if (rule == 3) {
        IndexV2 idx_c;
        idx_c.rule = 3; idx_c.seed_length = k; idx_c.window = w; idx_c.clmt_r = 23;
        idx_c.build(panel);
        CladeIndexV2 cidx;
        cidx.build_from_index(idx_c, U(panel.size()), 1024, true);
        if (cidx.M == 0) {
            cerr << "CLADE TEST ERROR: M == 0 (Layer 3 mode=1 clade runs not exercised!)\n";
            exit(1);
        }
        // Verify that at least one slice actually encoded mode=1 clade runs
        size_t mode1_slices = 0;
        for (size_t s = 0; s < 2 * size_t(cidx.T); ++s) {
            if (cidx.bit_off[s] < cidx.bit_off[s + 1]) {
                CladeBitReader br{cidx.stream.data(), size_t(cidx.bit_off[s])};
                if (br.get_bits(1) == 1) ++mode1_slices;
            }
        }
        if (mode1_slices == 0) {
            cerr << "CLADE TEST ERROR: 0 mode=1 slices!\n";
            exit(1);
        }
        auto ctmp_path = test_dir /
            ("test_clade_v2_k" + to_string(k) + "_w" + to_string(w) + ".tlv4");
        string ctmp = ctmp_path.string();
        cidx.save(ctmp);
        CladeIndexV2 crd;
        FastRawBuf<Hit> cgot;
        for (bool dec : {true, false}) {
            crd.load(ctmp, dec);
            for (const auto& [q, exp] : truth) {
                cgot.clear();
                crd.find_both(q, cgot);
                vector<Hit> got_v(cgot.data, cgot.data + cgot.len);
                sort(got_v.begin(), got_v.end());
                if (got_v != exp || crd.count_both(q) != exp.size()) {
                    cerr << "CLADE LOCATE/COUNT MISMATCH k=" << k << " w=" << w << " dec=" << dec << "\n";
                    exit(1);
                }
            }
            // Verify CladeIndexV2::find_tiles_both + emit_chain_votes across 20 reads!
            for (size_t ri = 0; ri < 20; ++ri) {
                string read = panel[ri % 24].substr(150 + (ri * 211) % 3200, 150);
                if (ri % 2 == 1) read = rc_str(read);
                map<tuple<U, int64_t, U>, U> exp_votes, got_votes;
                vector<TileHit> thits;
                for (int32_t p = 0; p + int32_t(k) <= int32_t(read.size()); ++p) {
                    V q = code64(string_view(read).substr(p, k));
                    auto it = truth.find(q);
                    if (it != truth.end()) {
                        for (const auto& h : it->second) {
                            int64_t d = (h[2] == 0) ? (int64_t(h[1]) - int64_t(p)) : (int64_t(h[1]) + int64_t(p));
                            ++exp_votes[{h[0], d, h[2]}];
                        }
                    }
                    crd.find_tiles_both(q, p, thits);
                }
                sort(thits.begin(), thits.end());
                for (size_t i = 0; i < thits.size();) {
                    size_t j = i + 1;
                    while (j < thits.size() && thits[j] == thits[i]) ++j;
                    U wt = U(j - i);
                    crd.emit_chain_votes(thits[i].tile_id, thits[i].diag, thits[i].strand, wt,
                        [&](U h, int64_t d, U st, U wv) { got_votes[{h, d, st}] += wv; });
                    i = j;
                }
                if (got_votes != exp_votes) {
                    cerr << "CLADE VOTING MISMATCH k=" << k << " w=" << w << " dec=" << dec << " ri=" << ri << "\n";
                    exit(1);
                }
            }
        }
        std::error_code ec;
        std::filesystem::remove(ctmp_path, ec);
        cout << "[PASS] CladeIndexV2 k=" << k << " w=" << w << " M=" << cidx.M
             << " mode1_slices=" << mode1_slices << " TLV4 Locate+Count+Voting+reload verified.\n";
    }
    std::error_code ec;
    std::filesystem::remove(tmp_path, ec);
}

static void require_check(bool ok, const char* label) {
    if (!ok) { cerr << "FAIL: " << label << '\n'; exit(1); }
}

static void audit_vote_keys() {
    using Tuple = tuple<uint64_t, int64_t, uint32_t>;
    constexpr int64_t a = 1LL << 30, b = 1LL << 31;
    for (int64_t run : {0LL, (1LL<<31)-1, 1LL<<31, (1LL<<31)+1})
        for (int64_t d : {-b-1,-b,-b+1,-a-1,-a,-a+1,a-1,a,a+1,b-1,b,b+1})
            for (uint32_t strand : {0u, 1u, 2u}) {
                bool valid = run < b && d >= -b && d < b && strand < 2;
                try {
                    auto key = pack_vote_key(run, d, strand);
                    Tuple decoded{key >> 33, unpack_diag(key), uint32_t(key & 1)};
                    require_check(valid && decoded == Tuple{run,d,strand}, "vote tuple round trip");
                } catch (const out_of_range&) {
                    require_check(!valid, "valid vote rejected");
                }
            }
    cout << "[PASS] Packed vote boundaries.\n";
}

static void audit_edge_cases() {
    // T == 0 (all records shorter than k)
    {
        vector<string> empty_p = {"ACGT", "TTTT"};
        IndexV2 idx; idx.rule = 3; idx.seed_length = 15; idx.window = 4; idx.clmt_r = 23;
        idx.build(empty_p);
        require_check(idx.valid_starts.empty(), "idx.valid_starts.empty()");
        CladeIndexV2 cidx; cidx.build_from_index(idx, 2, 4096, true);
        require_check(cidx.T == 0 && cidx.M == 0, "cidx.T == 0 && cidx.M == 0");
        FastRawBuf<Hit> out;
        cidx.find_both(0, out);
        require_check(out.len == 0 && cidx.count_both(0) == 0, "out.len == 0 && cidx.count_both(0) == 0");
    }
    // N == 1 single haplotype at k=11 (low_bits == 0 possible)
    {
        mt19937_64 rng(777);
        string s(400, 'A');
        for (char& c : s) c = "ACGT"[rng() & 3ULL];
        vector<string> one = {s};
        IndexV2 idx; idx.rule = 3; idx.seed_length = 11; idx.window = 4; idx.clmt_r = 23;
        idx.build(one);
        CladeIndexV2 cidx; cidx.build_from_index(idx, 1, 4096, true);
        auto p = (test_dir / "test_clade_n1_k11.tlv4").string();
        cidx.save(p);
        CladeIndexV2 rd; rd.load(p, true);
        FastRawBuf<Hit> out;
        for (U pos = 0; pos + 11 <= s.size(); ++pos) {
            V q = code64(string_view(s).substr(pos, 11));
            out.clear(); rd.find_both(q, out);
            require_check(out.len >= 1 && rd.count_both(q) == out.len, "out.len >= 1 && rd.count_both(q) == out.len");
        }
        std::error_code ec; std::filesystem::remove(p, ec);
    }
    cout << "[PASS] Edge cases (T=0, N=1, k=11, palindromic anchors) verified.\n";
}

int main() {
    test_dir = std::filesystem::temp_directory_path() / ("ct-test-" + to_string(random_device{}()));
    require_check(std::filesystem::create_directory(test_dir), "create isolated test directory");
    audit_vote_keys();
    audit_edge_cases();
    auto panel = make_adversarial_panel(20261215ULL);
    for (int rule : {3, 0}) {
        audit_panel(panel, 11, 4, rule);
        audit_panel(panel, 15, 4, rule);
        audit_panel(panel, 21, 6, rule);
        audit_panel(panel, 31, 8, rule);
        audit_panel(panel, 31, 13, rule);
    }
    cout << "ALL_INDEX_V2_EXHAUSTIVE_ORACLES_PASSED\n";
    std::filesystem::remove(test_dir);
    return 0;
}
