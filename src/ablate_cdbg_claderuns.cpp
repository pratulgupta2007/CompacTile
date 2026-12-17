// 2x2 Factorial Ablation: {cDBG (Pufferfish2/piscem), CLMT} x {Flat, CladeRuns}
// Extracts EVERY unitig's exact (haplotype, offset, strand) occurrence list from a built
// Pufferfish2 dense index via libpufferfish_fair.a (zero approximations, works for any k),
// feeds it into the EXACT SAME CladeIndexV2 Layer 3 clade-run encoder (W_anchor = 4096),
// verifies 100% exact roundtrip decoding across sampled unitigs, and reports exact Layer 3
// bytes (anc_tab, tile_occ_cnt, bit_off, stream) alongside flat ctable.bin / idx.ctab size.
#include "clade_origins.hpp"
#include <iomanip>
#include <sstream>

using namespace std;
using namespace tessv2;

struct WeightedVote { uint64_t key; uint32_t count; uint32_t _pad; };
extern "C" {
    void* dense_open(const char* path);
    void dense_close(void* p);
    size_t dense_project_votes_k(void* p, uint32_t ctg, uint32_t off, uint8_t fw, int32_t read_pos, uint32_t weight, size_t klen,
                                 void* ctx, WeightedVote* (*reserve_append)(void*, size_t));
}

static WeightedVote* reserve_votes_pf(void* ctx, size_t add) {
    return static_cast<FastRawBuf<WeightedVote>*>(ctx)->reserve_append(add);
}

static size_t read_json_u64(const string& path, const string& key) {
    ifstream f(path);
    if (!f) throw runtime_error("cannot open " + path);
    stringstream ss; ss << f.rdbuf();
    string s = ss.str();
    string pat = "\"" + key + "\"";
    auto pos = s.find(pat);
    if (pos == string::npos) throw runtime_error("key not found: " + key + " in " + path);
    pos = s.find(':', pos + pat.size());
    while (pos != string::npos && !isdigit((unsigned char)s[pos])) ++pos;
    return stoull(s.substr(pos));
}

static size_t count_fasta_records(const string& path) {
    ifstream f(path);
    if (!f) throw runtime_error("cannot open " + path);
    size_t n = 0; string ln;
    while (getline(f, ln)) if (!ln.empty() && ln[0] == '>') ++n;
    return n;
}

static size_t file_size_or0(const string& path) {
    ifstream f(path, ios::binary | ios::ate);
    return f ? size_t(f.tellg()) : 0;
}

int main(int argc, char** argv) {
    if (argc < 5) {
        cerr << "usage: ablate_cdbg_claderuns <pf2_dir> <ref.fa> <k> <W_anchor=4096>\n";
        return 2;
    }
    string pf2_dir = argv[1], ref_fa = argv[2];
    U klen = U(stoul(argv[3]));
    U W_anc = U(stoul(argv[4]));

    size_t n_haps = count_fasta_records(ref_fa);
    // Count contigs from ctg_offsets.bin (uint64_t array or bincode/compact_vector; read num_contigs from info.json or probe)
    size_t num_contigs = 0;
    try { num_contigs = read_json_u64(pf2_dir + "/info.json", "num_contigs"); }
    catch (...) {
        // Fallback: check info.json keys
        ifstream f(pf2_dir + "/info.json");
        stringstream ss; ss << f.rdbuf();
        throw runtime_error("Could not parse num_contigs from info.json: " + ss.str());
    }

    double t0 = now_s();
    void* pf = dense_open(pf2_dir.c_str());
    if (!pf) throw runtime_error("dense_open failed: " + pf2_dir);

    IndexV2 shell;
    shell.seed_length = klen;
    shell.window = (klen == 15) ? 4 : 8;
    shell.rule = 3;
    shell.valid_starts.assign(num_contigs, 1);
    shell.origins_begin.resize(num_contigs + 1, 0);
    shell.origins_rc_split.resize(num_contigs, 0);

    FastRawBuf<WeightedVote> buf;
    vector<array<U, 2>> fwd_tmp, rc_tmp;
    V total_occ = 0;
    for (size_t ctg = 0; ctg < num_contigs; ++ctg) {
        buf.clear();
        size_t n = dense_project_votes_k(pf, U(ctg), 0, 1, 0, 1, klen, &buf, reserve_votes_pf);
        fwd_tmp.clear(); rc_tmp.clear();
        for (size_t i = 0; i < n; ++i) {
            V key = buf.data[i].key;
            U h = U(key >> 33);
            int32_t d = int32_t(U((key >> 1) & 0xFFFFFFFFULL) - 0x40000000u);
            U st = U(key & 1ULL);
            if (d < 0) throw runtime_error("unexpected negative unitig coordinate");
            U pos = U(d);
            if (st == 0) fwd_tmp.push_back({h, pos});
            else rc_tmp.push_back({h, pos});
        }
        if (shell.origins.size() + fwd_tmp.size() + rc_tmp.size() > UINT32_MAX)
            throw runtime_error("total unitig origins exceed 32-bit offset limit");
        shell.origins_begin[ctg] = U(shell.origins.size());
        for (const auto& o : fwd_tmp) shell.origins.push_back(o);
        shell.origins_rc_split[ctg] = U(shell.origins.size());
        for (const auto& o : rc_tmp) shell.origins.push_back(o);
        total_occ += n;
    }
    shell.origins_begin[num_contigs] = U(shell.origins.size());
    double t1 = now_s();

    // Run EXACT SAME CladeIndexV2 Layer 3 encoder!
    CladeIndexV2 cidx;
    cidx.build_from_index(shell, U(n_haps), W_anc);
    double t2 = now_s();

    // Measure exact Layer 3 serialized bytes (identical to TLV4 save() Layer 3 section!)
    ostringstream oss(ios::binary);
    size_t b_anc = 0, b_occ = 0, b_off = 0, b_str = 0;
    {
        auto p0 = size_t(oss.tellp());
        if (cidx.M > 0) {
            U max_al = 0;
            for (U a = 0; a < cidx.M; ++a) max_al = max(max_al, cidx.anc_starts[a + 1] - cidx.anc_starts[a]);
            PackedWords64 al_p; al_p.allocate(cidx.M, bits_for(max_al));
            for (U a = 0; a < cidx.M; ++a) al_p.set(a, cidx.anc_starts[a + 1] - cidx.anc_starts[a]);
            al_p.save(oss);
            size_t tot_a = cidx.anc_tab.size();
            put_val(oss, V(tot_a));
            PackedWords64 ah_p, ap_p;
            ah_p.allocate(tot_a, cidx.hap_bits);
            ap_p.allocate(tot_a, cidx.pos_bits + 1);
            for (size_t i = 0; i < tot_a; ++i) {
                ah_p.set(i, cidx.anc_tab[i].h);
                ap_p.set(i, V(cidx.anc_tab[i].pos_rc));
            }
            ah_p.save(oss);
            ap_p.save(oss);
        }
        auto p1 = size_t(oss.tellp()); b_anc = p1 - p0;
        U max_occ = 0; for (U c : cidx.tile_occ_cnt) max_occ = max(max_occ, c);
        PackedWords64 occ_p; occ_p.allocate(cidx.T, bits_for(max_occ));
        for (size_t i = 0; i < cidx.T; ++i) occ_p.set(i, cidx.tile_occ_cnt[i]);
        occ_p.save(oss);
        auto p2 = size_t(oss.tellp()); b_occ = p2 - p1;
        CladeBitWriter off_bw;
        for (size_t s = 0; s < 2 * size_t(cidx.T); ++s) off_bw.put_gamma(cidx.bit_off[s + 1] - cidx.bit_off[s]);
        dump_vec(oss, off_bw.words);
        auto p3 = size_t(oss.tellp()); b_off = p3 - p2;
        dump_vec(oss, cidx.stream);
        auto p4 = size_t(oss.tellp()); b_str = p4 - p3;
    }

    // Exact verification across up to 50,000 unitigs (evenly strided across all contigs!)
    size_t step_v = max<size_t>(1, num_contigs / 50000);
    FastRawBuf<Hit> dec;
    vector<Hit> ref_h, dec_h;
    size_t verified_ctgs = 0; V verified_occs = 0;
    for (size_t ctg = 0; ctg < num_contigs; ctg += step_v) {
        dec.clear();
        cidx.decode_slice_hits(2 * ctg, 0, 0, dec);
        cidx.decode_slice_hits(2 * ctg + 1, 1, 0, dec);
        dec_h.assign(dec.data, dec.data + dec.len);
        sort(dec_h.begin(), dec_h.end());

        ref_h.clear();
        U b0 = shell.origins_begin[ctg], sp = shell.origins_rc_split[ctg], b1 = shell.origins_begin[ctg + 1];
        for (U j = b0; j < sp; ++j) ref_h.push_back({shell.origins[j][0], shell.origins[j][1], 0});
        for (U j = sp; j < b1; ++j) ref_h.push_back({shell.origins[j][0], shell.origins[j][1], 1});
        sort(ref_h.begin(), ref_h.end());

        if (dec_h != ref_h) throw runtime_error("VERIFY MISMATCH on unitig " + to_string(ctg));
        ++verified_ctgs; verified_occs += ref_h.size();
    }

    dense_close(pf);
    size_t l3_tot = b_anc + b_occ + b_off + b_str;
    size_t pf2_ctab = file_size_or0(pf2_dir + "/ctable.bin");
    size_t pf2_ctgoff = file_size_or0(pf2_dir + "/ctg_offsets.bin");
    size_t pf2_dict = 0;
    for (const char* fn : {"info.json", "mphf.bin", "seq.bin", "refseq.bin", "reflengths.bin",
                           "refAccumLengths.bin", "complete_ref_lens.bin", "rank.bin", "pos.bin"})
        pf2_dict += file_size_or0(pf2_dir + "/" + fn);
    cout << fixed << setprecision(4)
         << "CDBG_CLADERUNS_VERIFY=PASS k=" << klen << " N=" << n_haps << " W_anc=" << W_anc
         << " unitigs=" << num_contigs << " occs=" << total_occ << " M_anc=" << cidx.M
         << " anc_entries=" << cidx.anc_tab.size()
         << " verified_ctgs=" << verified_ctgs << " verified_occs=" << verified_occs
         << " extract_s=" << (t1 - t0) << " encode_s=" << (t2 - t1)
         << " pf2_dict_mib=" << (double(pf2_dict) / 1048576.0)
         << " pf2_ctable_mib=" << (double(pf2_ctab + pf2_ctgoff) / 1048576.0)
         << " pf2_total_mib=" << (double(pf2_dict + pf2_ctab + pf2_ctgoff) / 1048576.0)
         << " pf2_dict_plus_l3_mib=" << (double(pf2_dict + l3_tot) / 1048576.0)
         << " l3_total_bytes=" << l3_tot << " l3_total_mib=" << (double(l3_tot) / 1048576.0)
         << " l3_anc_mib=" << (double(b_anc) / 1048576.0)
         << " l3_occ_mib=" << (double(b_occ) / 1048576.0)
         << " l3_off_mib=" << (double(b_off) / 1048576.0)
         << " l3_stream_mib=" << (double(b_str) / 1048576.0) << "\n";
    return 0;
}
