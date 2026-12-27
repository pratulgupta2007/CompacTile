#include "compactile.hpp"
#include <cassert>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#ifndef _WIN32
#include <sys/resource.h>
#endif

using namespace compactile;

static double rss_mib() {
#ifndef _WIN32
    struct rusage ru{};
    getrusage(RUSAGE_SELF, &ru);
    return double(ru.ru_maxrss) / 1024.0;
#else
    return 0.0;
#endif
}

static std::string tmp_path(const char* name) {
    return (std::filesystem::temp_directory_path() / name).string();
}

static std::string rc_str(std::string_view s) {
    std::string r(s.size(), 'A');
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[s.size() - 1 - i];
        r[i] = (c == 'A') ? 'T' : (c == 'C') ? 'G' : (c == 'G') ? 'C' : (c == 'T') ? 'A' : 'N';
    }
    return r;
}

static U64 pack_k(std::string_view s) {
    U64 w = 0;
    for (char c : s) w = (w << 2) | U64(base4_safe(c));
    return w;
}

static std::vector<Hit> brute_locate(const std::vector<std::string>& seqs, std::string_view pat) {
    std::vector<Hit> exp;
    std::string rpat = rc_str(pat);
    const size_t L = pat.size();
    for (U32 h = 0; h < seqs.size(); ++h) {
        for (size_t p = 0; p + L <= seqs[h].size(); ++p) {
            if (std::string_view(seqs[h]).substr(p, L) == pat) exp.push_back({h, U32(p), 0u});
            if (std::string_view(seqs[h]).substr(p, L) == rpat) exp.push_back({h, U32(p), 1u});
        }
    }
    std::sort(exp.begin(), exp.end());
    return exp;
}

int main() {
    // 1. Mode-2 satellite 5-bp insertion regression test
    {
        std::mt19937_64 rng(42);
        const char* ACGT = "ACGT";
        std::string mon(171, 'A');
        for (char& c : mon) c = ACGT[rng() & 3];
        std::vector<std::string> seqs;
        for (int h = 0; h < 20; ++h) {
            std::string s;
            for (int rep = 0; rep < 40; ++rep) {
                s += mon;
                if (h == 7 && rep == 19) s += "ACGTA"; // single 5-bp insertion -> gcd(171,176)=1
            }
            seqs.push_back(std::move(s));
        }
        CompacTile idx;
        idx.cfg.k_min = 31; idx.cfg.window = 13; idx.cfg.slt_r = 23; idx.cfg.num_threads = 4;
        idx.build_streaming([&](auto&& emit) { for (const auto& s : seqs) emit(s); });
        auto brk = idx.layer_breakdown();
        std::cout << "TEST1_SAT_INS l3_stream_bytes=" << brk.l3_stream_bytes << " total_bytes=" << brk.total_bytes() << "\n";
        if (brk.l3_stream_bytes > 2000) {
            std::cerr << "FAIL: Mode-2 satellite stream inflated to " << brk.l3_stream_bytes << " bytes!\n";
            return 1;
        }
        std::string q = mon.substr(20, 31);
        FastRawBuf<Hit> got_buf;
        idx.find_both(pack_k(q), got_buf);
        std::vector<Hit> got(got_buf.data, got_buf.data + got_buf.len);
        std::sort(got.begin(), got.end());
        auto exp = brute_locate(seqs, q);
        if (got != exp) {
            std::cerr << "FAIL: satellite locate mismatch got=" << got.size() << " exp=" << exp.size() << "\n";
            return 1;
        }
        std::cout << "TEST1_PASS hits=" << got.size() << "\n";
    }

    // 2. Whole-file checksum (500 single-bit flips + truncation + bad header + 0 MiB RSS spike) & gzip rejection
    {
        std::mt19937_64 rng(123);
        const char* ACGT = "ACGT";
        std::vector<std::string> seqs(16, std::string(4000, 'A'));
        for (char& c : seqs[0]) c = ACGT[rng() & 3];
        for (int h = 1; h < 16; ++h) {
            seqs[h] = seqs[0];
            for (int m = 0; m < 40; ++m) seqs[h][rng() % 4000] = ACGT[rng() & 3];
        }
        // Write FASTA with record names and test roundtrip + bit flips
        const std::string fa_ok = tmp_path("ct_test_names.fa");
        {
            std::ofstream of(fa_ok);
            for (size_t h = 0; h < seqs.size(); ++h) of << ">hap_" << h << " desc_ignored\n" << seqs[h] << "\n";
        }
        CompacTile idx;
        idx.cfg.k_min = 31; idx.cfg.window = 13; idx.cfg.slt_r = 23; idx.cfg.num_threads = 1;
        idx.build_from_fasta(fa_ok);
        const std::string p_ok = tmp_path("ct_test_ok.ctv3");
        idx.save(p_ok);

        CompacTile idx_ld;
        idx_ld.load(p_ok);
        if (idx_ld.record_names.size() != seqs.size() || idx_ld.seq_name(5) != "hap_5") {
            std::cerr << "FAIL: record_names roundtrip failed!\n";
            return 1;
        }

        std::ifstream f(p_ok, std::ios::binary | std::ios::ate);
        size_t sz = size_t(f.tellg());
        f.seekg(0);
        std::vector<char> raw(sz);
        f.read(raw.data(), std::streamsize(sz));
        f.close();

        const std::string p_bad = tmp_path("ct_test_bitflip.ctv3");
        auto bad = raw;
        double r0 = rss_mib();
        int rejected = 0;
        for (int t = 0; t < 500; ++t) {
            size_t bidx = size_t(rng() % sz);
            char mask = char(1u << (rng() & 7));
            bad[bidx] ^= mask;
            {
                std::ofstream o(p_bad, std::ios::binary);
                o.write(bad.data(), std::streamsize(bad.size()));
            }
            bad[bidx] ^= mask;
            bool threw = false;
            try { CompacTile tmp; tmp.load(p_bad); } catch (const std::exception&) { threw = true; }
            if (!threw) {
                std::cerr << "FAIL: single-bit flip at byte " << bidx << " was not rejected!\n";
                return 1;
            }
            ++rejected;
        }
        // Truncated file check
        {
            std::ofstream o(p_bad, std::ios::binary);
            o.write(raw.data(), std::streamsize(sz / 2));
            o.close();
            bool threw = false;
            try { CompacTile tmp; tmp.load(p_bad); } catch (const std::exception&) { threw = true; }
            if (!threw) { std::cerr << "FAIL: truncated file was not rejected!\n"; return 1; }
        }
        double r1 = rss_mib();
#if defined(__SANITIZE_ADDRESS__)
        constexpr double max_drss = 64.0;
#else
        constexpr double max_drss = 16.0;
#endif
        if ((r1 - r0) > max_drss) {
            std::cerr << "FAIL: corrupted load caused RSS spike " << (r1 - r0) << " MiB!\n";
            return 1;
        }

        // Truncated gzip & unsupported compressed binary format rejection tests
        {
            const std::string gz_fa = tmp_path("ct_test_trunc.fa.gz");
            std::ofstream o(gz_fa, std::ios::binary);
            const unsigned char gz_hdr[4] = {0x1Fu, 0x8Bu, 0x08u, 0x00u};
            o.write(reinterpret_cast<const char*>(gz_hdr), 4);
            o.close();
            bool threw = false;
            try { CompacTile tmp; tmp.build_from_fasta(gz_fa); } catch (const std::exception&) { threw = true; }
            if (!threw) { std::cerr << "FAIL: truncated gzip FASTA input was not rejected!\n"; return 1; }
        }
        {
            const std::string bz_fa = tmp_path("ct_test_fake.fa.bz2");
            std::ofstream o(bz_fa, std::ios::binary);
            const unsigned char bz_hdr[4] = {'B', 'Z', 'h', '9'};
            o.write(reinterpret_cast<const char*>(bz_hdr), 4);
            o.close();
            bool threw = false;
            try { CompacTile tmp; tmp.build_from_fasta(bz_fa); } catch (const std::exception&) { threw = true; }
            if (!threw) { std::cerr << "FAIL: bzip2 FASTA input was not rejected!\n"; return 1; }
        }
        std::cout << "TEST2_CHECKSUM_GZIP_PASS flips_rejected=" << rejected << "/500 drss_mib=" << (r1 - r0) << "\n";
    }

    // 3. 1t==4t Determinism + Save/Load + Odd k in {11,15,21,25,31} + Short-l [19..30] + VarLen [31..1000] + Loc-S Oracle
    {
        std::mt19937_64 rng(999);
        const char* ACGT = "ACGT";
        std::vector<std::string> seqs(10);
        std::string b(3500, 'A');
        for (char& c : b) c = ACGT[rng() & 3];
        for (int h = 0; h < 10; ++h) {
            seqs[h] = b;
            for (int m = 0; m < 60; ++m) seqs[h][rng() % 3500] = ACGT[rng() & 3];
            if (h == 3) seqs[h].insert(1500, "NNNNN");
            if (h == 4) seqs[h] = "ACGTACGTACGTACGTACGTACGTA" + std::string("NNN") + seqs[h]; // 25-bp ACGT island (<31)!
            if (h == 5) seqs[h] += "NNN" + std::string("TGCATGCATGCATGCATGCAT"); // 21-bp trailing island (<31)!
        }
        // Add an exact palindrome and repeat block to stress heavy anchors + LEG + short-l palindromes
        std::string pal24 = "ACGTTGCACGTATGCA" "TGCATACGTGCAACGT"; // 32-bp palindrome
        seqs[0].replace(0, 32, pal24);
        seqs[1].replace(seqs[1].size() - 32, 32, pal24);

        CompacTile i1, i4;
        i1.cfg.num_threads = 1; i4.cfg.num_threads = 4;
        i1.build_from_vec(seqs);
        i4.build_from_vec(seqs);
        const std::string d1 = tmp_path("ct_det1.ctv3"), d4 = tmp_path("ct_det4.ctv3");
        i1.save(d1); i4.save(d4);
        std::ifstream a(d1, std::ios::binary), c(d4, std::ios::binary);
        std::string sa((std::istreambuf_iterator<char>(a)), {}), sc((std::istreambuf_iterator<char>(c)), {});
        if (sa != sc) { std::cerr << "FAIL: 1t vs 4t not byte-identical!\n"; return 1; }

        CompacTile ld;
        ld.load(d1);

        // Verify all l in [19..30] (short-l centered mod6 + RunCapTable) including run starts/ends, <31 islands, palindromes, absent
        VarLenScratch vs;
        FastRawBuf<Hit> got_buf;
        U64 short_checked = 0;
        for (U32 L = 19u; L <= 30u; ++L) {
            std::vector<std::string> pats;
            // Edge patterns: start of seq 0 (palindrome), end of seq 1, inside 25-bp & 21-bp islands, near N-gap
            pats.push_back(seqs[0].substr(0, L));
            pats.push_back(seqs[1].substr(seqs[1].size() - L, L));
            if (L <= 25u) pats.push_back(seqs[4].substr(0, L));
            if (L <= 21u) pats.push_back(seqs[5].substr(seqs[5].size() - L, L));
            pats.push_back(seqs[3].substr(1500 - L, L));
            pats.push_back(seqs[3].substr(1505, L));
            for (int q = 0; q < 20; ++q) {
                const auto& src = seqs[q % seqs.size()];
                size_t p0 = rng() % (src.size() - L);
                std::string pat = src.substr(p0, L);
                if (pat.find('N') == std::string::npos) pats.push_back(pat);
            }
            // Absent random pattern
            std::string abs_p(L, 'A');
            for (char& ch : abs_p) ch = ACGT[rng() & 3];
            pats.push_back(abs_p);

            for (const auto& pat : pats) {
                U64 cnt = ld.count_varlen(pat, vs);
                got_buf.clear();
                ld.locate_varlen(pat, got_buf, vs);
                std::vector<Hit> got(got_buf.data, got_buf.data + got_buf.len);
                std::sort(got.begin(), got.end());
                auto exp = brute_locate(seqs, pat);
                if (cnt != exp.size() || got != exp) {
                    std::cerr << "FAIL: short-l L=" << L << " pat=" << pat
                              << " cnt=" << cnt << " got=" << got.size() << " exp=" << exp.size() << "\n";
                    return 1;
                }
                ++short_checked;
            }
        }

        // Verify VarLen l in {31, 32, 65, 150, 320, 1000} (present + absent + chimeric) + Loc-S sorted_hint
        U64 varlen_checked = 0;
        for (U32 L : {31u, 32u, 65u, 150u, 320u, 1000u}) {
            for (int q = 0; q < 30; ++q) {
                const auto& src = seqs[q % seqs.size()];
                size_t p0 = rng() % (src.size() - L);
                std::string pat = src.substr(p0, L);
                if (pat.find('N') != std::string::npos) continue;
                if (q % 7 == 0) pat[L / 2] = ACGT[(base4_safe(pat[L / 2]) + 1) & 3]; // absent/chimeric
                U64 cnt = ld.count_varlen(pat, vs);
                got_buf.clear();
                ld.locate_varlen(pat, got_buf, vs);
                std::vector<Hit> got(got_buf.data, got_buf.data + got_buf.len);
                std::sort(got.begin(), got.end());
                auto exp = brute_locate(seqs, pat);
                if (cnt != exp.size() || got != exp) {
                    std::cerr << "FAIL: VarLen L=" << L << " cnt=" << cnt
                              << " got=" << got.size() << " exp=" << exp.size() << "\n";
                    return 1;
                }
                if (L == 31u) {
                    got_buf.clear();
                    ld.find_both_sorted_hint(pack_k(pat), got_buf);
                    std::vector<Hit> gs(got_buf.data, got_buf.data + got_buf.len);
                    std::sort(gs.begin(), gs.end());
                    if (gs != exp || ld.count_both(pack_k(pat)) != exp.size()) {
                        std::cerr << "FAIL: find_both_sorted_hint mismatch!\n";
                        return 1;
                    }
                }
                ++varlen_checked;
            }
        }

        // Multi-k oracle: odd k in {11, 15, 21, 25, 31} with save/load roundtrip!
        U64 multik_checked = 0;
        std::vector<std::string> mseqs(seqs.begin(), seqs.begin() + 4);
        for (U32 k : {11u, 15u, 21u, 25u, 31u}) {
            CompacTile mk;
            mk.cfg.k_min = k;
            mk.cfg.window = std::max<U32>(3u, (k - 1u) / 2u);
            mk.cfg.slt_r = 23u;
            mk.cfg.num_threads = 2;
            mk.build_from_vec(mseqs);
            const std::string mp = tmp_path("ct_mk.ctv3");
            mk.save(mp);
            CompacTile mk2;
            mk2.load(mp);
            for (int q = 0; q < 25; ++q) {
                const auto& src = mseqs[q % mseqs.size()];
                size_t p0 = rng() % (src.size() - k);
                std::string pat = src.substr(p0, k);
                if (pat.find('N') != std::string::npos) continue;
                U64 qw = pack_k(pat);
                got_buf.clear();
                mk2.find_both(qw, got_buf);
                std::vector<Hit> got(got_buf.data, got_buf.data + got_buf.len);
                std::sort(got.begin(), got.end());
                auto exp = brute_locate(mseqs, pat);
                if (mk2.count_both(qw) != exp.size() || got != exp) {
                    std::cerr << "FAIL: multi-k k=" << k << " mismatch!\n";
                    return 1;
                }
                ++multik_checked;
            }
        }
        std::cout << "TEST3_ORACLE_DET_PASS short_l=" << short_checked
                  << " varlen=" << varlen_checked << " multik=" << multik_checked
                  << " byte_identical_1t_4t=1\n";
    }

    // 4. Theorem 1 (ii) and (iii) against shipped LP-SLT cut engine
    {
        std::mt19937_64 rng(2027);
        const char* ACGT = "ACGT";
        const U32 k = 31, s = 16;
        struct Case { const char* name; U32 L, r, period, trials; };
        const Case cases[] = {{"random_600_r23", 600, 23, 0, 611}, {"random_20k_r23", 20000, 23, 0, 300},
                              {"period37_5k_r23", 5000, 23, 37, 300}, {"period171_5k_r23", 5000, 23, 171, 300},
                              {"random_20k_r150", 20000, 150, 0, 300}, {"random_20k_r400", 20000, 400, 0, 300}};
        U64 total_edits = 0, final_checked = 0, bisect_cases = 0, rc_checked = 0;
        for (const auto& cs : cases) {
            U64 case_final = 0, case_bis = 0;
            for (U32 trial = 0; trial < cs.trials; ++trial) {
                std::string seq(cs.L, 'A');
                if (cs.period) {
                    std::string mon(cs.period, 'A');
                    for (char& c : mon) c = ACGT[rng() & 3];
                    for (U32 i = 0; i < cs.L; ++i) seq[i] = mon[i % cs.period];
                } else {
                    for (char& c : seq) c = ACGT[rng() & 3];
                }
                const U32 p = cs.L / 4 + U32(rng() % (cs.L / 2));
                const U32 d = U32(rng() % 21);
                U32 ins_len = U32(rng() % 21);
                if (d == 0 && ins_len == 0) ins_len = 1;
                std::string rep(ins_len, 'A');
                for (char& c : rep) c = ACGT[rng() & 3];
                const std::string seq2 = seq.substr(0, p) + rep + seq.substr(p + d);
                std::vector<U32> p1, f1, p2, f2;
                CompacTile::slt_cuts_on_run(seq, k, cs.r, p1, f1);
                CompacTile::slt_cuts_on_run(seq2, k, cs.r, p2, f2);
                const int64_t shift = int64_t(ins_len) - int64_t(d);
                const int64_t lo = int64_t(p) - int64_t(cs.r + s / 2);
                const int64_t hi1 = int64_t(p + d + cs.r + s / 2), hi2 = int64_t(p + ins_len + cs.r + s / 2);
                auto outside1 = [&](const std::vector<U32>& c) {
                    std::vector<int64_t> o;
                    for (U32 g : c) { if (int64_t(g) <= lo) o.push_back(g); else if (int64_t(g) >= hi1) o.push_back(int64_t(g) + shift); }
                    return o;
                };
                auto outside2 = [&](const std::vector<U32>& c) {
                    std::vector<int64_t> o;
                    for (U32 g : c) if (int64_t(g) <= lo || int64_t(g) >= hi2) o.push_back(g);
                    return o;
                };
                if (outside1(p1) != outside2(p2)) {
                    std::cerr << "FAIL: Theorem 1(iii) primary-cut locality, case " << cs.name << " trial " << trial << "\n";
                    return 1;
                }
                auto touches_long = [&](const std::vector<U32>& pc, int64_t hi) {
                    for (size_t i = 0; i + 1 < pc.size(); ++i)
                        if (int64_t(pc[i + 1]) > lo && int64_t(pc[i]) < hi && pc[i + 1] - pc[i] > CompacTile::SLT_M) return true;
                    return false;
                };
                if (touches_long(p1, hi1) || touches_long(p2, hi2)) {
                    ++case_bis;
                } else {
                    if (outside1(f1) != outside2(f2)) {
                        std::cerr << "FAIL: Theorem 1(iii) final-cut locality, case " << cs.name << " trial " << trial << "\n";
                        return 1;
                    }
                    ++case_final;
                }
                std::vector<U32> pr, fr;
                CompacTile::slt_cuts_on_run(rc_str(seq), k, cs.r, pr, fr);
                std::vector<U32> mirrored;
                for (auto it = f1.rbegin(); it != f1.rend(); ++it) mirrored.push_back(cs.L - *it);
                if (mirrored != fr) {
                    std::cerr << "FAIL: Theorem 1(ii) reverse-complement symmetry, case " << cs.name << " trial " << trial << "\n";
                    return 1;
                }
                ++rc_checked;
                ++total_edits;
            }
            final_checked += case_final;
            bisect_cases += case_bis;
            std::cout << "TEST4_CASE " << cs.name << " edits=" << cs.trials << " final_cut_checks=" << case_final
                      << " bisection_outside_hypothesis=" << case_bis << "\n";
        }
        std::cout << "TEST4_THM1_PASS edits=" << total_edits << " primary_checks=" << total_edits
                  << " final_checks=" << final_checked << " bisection_cases=" << bisect_cases << " rc_checks=" << rc_checked << "\n";
    }

    // 5. Theorem 2 / Mode-1 alternating-gap vs. flat-gap regression (exact oracle parity)
    {
        const std::string a31 = "ACGTTGCCGAATGCTTAAGCTGAGCACTGAC";
        const std::string b31 = "TTGCATGCAGCTGATCGTAGCTAGCTGATCG";
        std::vector<std::string> alt_seqs, flat_seqs;
        for (int h = 0; h < 64; ++h) {
            alt_seqs.push_back(a31 + ((h & 1) ? "NN" : "N") + b31);
            flat_seqs.push_back(a31 + "N" + b31);
        }
        CompacTile ialt, iflat;
        ialt.cfg.k_min = iflat.cfg.k_min = 31;
        ialt.cfg.slt_r = iflat.cfg.slt_r = 15;
        ialt.cfg.num_threads = iflat.cfg.num_threads = 1;
        ialt.build_from_vec(alt_seqs);
        iflat.build_from_vec(flat_seqs);
        for (const std::string& q : {a31, b31}) {
            U64 kmer = pack_k(q);
            auto exp_alt = brute_locate(alt_seqs, q);
            auto exp_flat = brute_locate(flat_seqs, q);
            FastRawBuf<Hit> b_alt, b_flat;
            ialt.find_both(kmer, b_alt);
            iflat.find_both(kmer, b_flat);
            std::vector<Hit> got_alt(b_alt.data, b_alt.data + b_alt.len);
            std::vector<Hit> got_flat(b_flat.data, b_flat.data + b_flat.len);
            std::sort(got_alt.begin(), got_alt.end());
            std::sort(got_flat.begin(), got_flat.end());
            if (got_alt != exp_alt || ialt.count_both(kmer) != exp_alt.size() ||
                got_flat != exp_flat || iflat.count_both(kmer) != exp_flat.size()) {
                std::cerr << "FAIL: Theorem 2 alternating-gap regression mismatch!\n";
                return 1;
            }
        }
        std::cout << "TEST5_ALTGAP_PASS alt_l3_bytes=" << ialt.layer_breakdown().l3_stream_bytes
                  << " flat_l3_bytes=" << iflat.layer_breakdown().l3_stream_bytes << "\n";
    }
    std::cout << "ALL_COMPACTILE_TESTS_PASSED\n";
    return 0;
}
