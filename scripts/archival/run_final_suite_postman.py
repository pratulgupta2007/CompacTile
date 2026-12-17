#!/usr/bin/env python3
"""Final unified Postman benchmark suite:
1. 15-donor multi-ancestry full-gene HLA diploid genotyping (CLMT_clade, CLMT_clade+Cor1, PF2_dense, Move-r locate-rlzsa)
2. Full unprojected chr21 Move-r locate-rlzsa + unprojected chr21 N=10,25,50 scaling (CLMT_clade, CLMT_flat, Move-r, piscem)
3. Unified orientation-coherent v2 receipts (chr8p23.1, chr17q21.31, true maj-orient CDC, HLA flip audit, HLA NA11995 CLMT_clade, MHC, chr19, 4-panel composite)
"""
import gzip
import json
import os
import random
import re
import subprocess
import time
from pathlib import Path

HOME = Path.home()
V2 = HOME / "tesslocate_v2"
RES = V2 / "results"
WORK = Path("/tmp/final_suite_20261215")
WORK.mkdir(parents=True, exist_ok=True)
T3 = Path("/tmp/pilot_t3")


def cpu_freq_ghz():
    try:
        vals = []
        for i in range(8):
            p = Path(f"/sys/devices/system/cpu/cpu{i}/cpufreq/scaling_cur_freq")
            if p.exists():
                vals.append(int(p.read_text().strip()) / 1e6)
        return round(sum(vals) / len(vals), 3) if vals else None
    except Exception:
        return None


def run_cmd(cmd, cwd=None, measure_rss=False):
    rss_file = WORK / "_last.rss"
    if measure_rss:
        rss_file.unlink(missing_ok=True)
        cmd = [str(V2 / "build/measure"), str(rss_file)] + [str(x) for x in cmd]
    else:
        cmd = [str(x) for x in cmd]
    t0 = time.perf_counter()
    p = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True)
    dt = time.perf_counter() - t0
    if p.returncode != 0:
        raise RuntimeError(f"CMD FAILED ({p.returncode}): {' '.join(cmd)}\nSTDOUT:\n{p.stdout[-1500:]}\nSTDERR:\n{p.stderr[-1500:]}")
    out = p.stdout + "\n" + p.stderr
    rss_kib = int(rss_file.read_text().strip()) if (measure_rss and rss_file.exists()) else None
    return out, dt, rss_kib


def parse_kv(line):
    d = {}
    for tok in line.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                if "." in v or "e" in v.lower():
                    d[k] = float(v)
                else:
                    d[k] = int(v)
            except ValueError:
                d[k] = v
    return d


def extract_n_fasta(src, dst, n):
    if Path(dst).exists():
        return
    cnt = 0
    with open(src) as fin, open(dst, "w") as fout:
        for ln in fin:
            if ln.startswith(">"):
                cnt += 1
                if cnt > n:
                    break
            fout.write(ln)


def score_2field(called_pair, truth_pair):
    # Match multiset of 2 alleles (order-independent)
    c = sorted(called_pair)
    t = sorted(truth_pair)
    rem = list(t)
    hits = 0
    for a in c:
        if a in rem:
            rem.remove(a)
            hits += 1
    return hits


def move_link_libs():
    mb = V2 / "build/move-build"
    return [
        str(mb / "libmove_r_instantiations.a"),
        str(mb / "libmove_r_pfp_integer.a"),
        str(mb / "external/pfp-rlbwt/libpfp_rlbwt.a"),
        str(mb / "liblibsais.a"),
        str(mb / "liblibsais40.a"),
        str(mb / "external/move-data-structure/libmove_cache_lines.a"),
        str(mb / "external/move-data-structure/libmove_data_structure_instantiations.a"),
        str(mb / "external/string-utils/libstring_utils_sort.a"),
        str(mb / "external/string-utils/libsdsl_core.a"),
        "/usr/lib/libtbb.so.12.16", "-latomic",
        str(mb / "liblibsais48.a"),
        "/usr/lib/libgomp.so", "-lpthread", "-ldl", "-lm",
    ]


def run_part1_hla_15donors(bench_clade_bin):
    print("\n================ PART 1: 15-DONOR FULL-GENE HLA GENOTYPING ================", flush=True)
    freq0 = cpu_freq_ghz()
    # Compile genotyper with updated clade_origins.hpp + libpufferfish_fair.a + libmove_backend.a
    geno_bin = T3 / "pilot_hla_genotyper_v2"
    run_cmd([
        "g++", "-std=c++20", "-O3", "-DNDEBUG", "-march=native",
        f"-I{V2 / 'src'}", f"-I{HOME / 'postman_unified_20261213'}",
        str(T3 / "pilot_hla_genotyper.cpp"),
        str(V2 / "build/libpufferfish_fair.a"),
        str(V2 / "build/libmove_backend.a"),
    ] + move_link_libs() + ["-o", str(geno_bin)])
    ref_fa = HOME / "postman_unified_20261213/HLA_inputs/ref.fa"
    ids_f = HOME / "postman_unified_20261213/HLA_inputs/ids"
    alist = T3 / "Allelelist.txt"
    cl15 = WORK / "hla_k15_v2.tlv4"
    cl31 = WORK / "hla_k31_v2.tlv4"
    run_cmd(["taskset", "-c", "0", bench_clade_bin, "build", "clmt", cl15, ref_fa, "15", "4", "23", "4096", "1"])
    run_cmd(["taskset", "-c", "0", bench_clade_bin, "build", "clmt", cl31, ref_fa, "31", "13", "23", "4096", "1"])

    pf15 = V2 / "cache_hla/pf2_dense"
    pf31 = V2 / "work_v2/u2_k31/HLA/pf2_dense_k31"
    mv_rlz = V2 / "cache_hla/move_rlzsa.idx"

    truth = json.loads((T3 / "donors_15/donors_15_truth.json").read_text())
    core3 = ["NA12812", "HG00096", "NA06984"]
    all_donors = core3 + sorted(d for d in truth if d not in core3)

    rows = []
    tot_alleles = 0
    tot_correct_k15 = 0
    tot_correct_k31 = 0
    for d in all_donors:
        if d in core3:
            r1 = HOME / f"native_provider_replication_dec13/{d}/1.fq"
            r2 = HOME / f"native_provider_replication_dec13/{d}/2.fq"
        else:
            r1 = T3 / f"donors_15/{d}/1.fq"
            r2 = T3 / f"donors_15/{d}/2.fq"

        drec = {"donor": d, "region": truth[d]["region"], "pop": truth[d]["pop"], "truth": {g: truth[d][g] for g in ("HLA-A", "HLA-B", "HLA-C")}, "runs": {}}
        configs = [
            ("k15_clade", "clade", cl15, 15, 4, 0),
            ("k15_clade_pig21", "clade_pig", cl15, 15, 4, 21),
            ("k15_pf2", "pf2", pf15, 15, 4, 0),
            ("k31_clade", "clade", cl31, 31, 13, 0),
            ("k31_pf2", "pf2", pf31, 31, 13, 0),
        ]
        if d in core3:
            configs.append(("k15_move_rlz", "move_rlz", mv_rlz, 15, 4, 0))
            configs.append(("k31_move_rlz", "move_rlz", mv_rlz, 31, 13, 0))

        for tag, mode, idxp, k, w, th in configs:
            out, _, _ = run_cmd([
                "taskset", "-c", "0", geno_bin, mode, idxp, ref_fa, ids_f, alist, r1, r2, str(k), str(w), str(th)
            ])
            gln = [ln for ln in out.splitlines() if ln.startswith("GENOTYPE_RESULT")][0]
            kv = parse_kv(gln)
            calls = {}
            for ln in out.splitlines():
                m = re.match(r"\s*CALL\s+(HLA-[ABC]):\s+(\S+)\s+(\S+)", ln)
                if m:
                    calls[m.group(1)] = [m.group(2), m.group(3)]
            hits = sum(score_2field(calls.get(g, ["NONE", "NONE"]), truth[d][g]) for g in ("HLA-A", "HLA-B", "HLA-C"))
            kv["calls"] = calls
            kv["correct_of_6"] = hits
            drec["runs"][tag] = kv

        # Verify exact bit-for-bit digest agreement across exact engines (clade == pf2 == move_rlz)
        dig15_cl = drec["runs"]["k15_clade"]["digest"]
        dig15_pg = drec["runs"]["k15_clade_pig21"]["digest"]
        dig15_pf = drec["runs"]["k15_pf2"]["digest"]
        assert dig15_cl == dig15_pf, f"Digest mismatch k15 clade vs pf2 on {d}"
        drec["pig21_exact_digest_match"] = (dig15_cl == dig15_pg)
        drec["pig21_exact_calls_match"] = (drec["runs"]["k15_clade"]["calls"] == drec["runs"]["k15_clade_pig21"]["calls"])
        dig31_cl = drec["runs"]["k31_clade"]["digest"]
        dig31_pf = drec["runs"]["k31_pf2"]["digest"]
        assert dig31_cl == dig31_pf, f"Digest mismatch k31 clade vs pf2 on {d}"
        mv_str = ""
        if d in core3:
            assert dig15_cl == drec["runs"]["k15_move_rlz"]["digest"], f"Digest mismatch k15 move_rlz on {d}"
            assert dig31_cl == drec["runs"]["k31_move_rlz"]["digest"], f"Digest mismatch k31 move_rlz on {d}"
            sp_mv15 = drec["runs"]["k15_move_rlz"]["total_s"] / drec["runs"]["k15_clade_pig21"]["total_s"]
            sp_mv31 = drec["runs"]["k31_move_rlz"]["total_s"] / drec["runs"]["k31_clade"]["total_s"]
            mv_str = f", vs_move_rlz={sp_mv15:.2f}x(k15)/{sp_mv31:.2f}x(k31) [{drec['runs']['k15_move_rlz']['total_s']:.1f}s/{drec['runs']['k31_move_rlz']['total_s']:.1f}s]"

        c15 = drec["runs"]["k15_clade"]["correct_of_6"]
        c31 = drec["runs"]["k31_clade"]["correct_of_6"]
        tot_alleles += 6
        tot_correct_k15 += c15
        tot_correct_k31 += c31
        sp15 = drec["runs"]["k15_pf2"]["total_s"] / drec["runs"]["k15_clade_pig21"]["total_s"]
        sp31 = drec["runs"]["k31_pf2"]["total_s"] / drec["runs"]["k31_clade"]["total_s"]
        print(f"  [PASS] {d} ({truth[d]['region']}/{truth[d]['pop']}): k15={c15}/6 ({sp15:.2f}x vs PF2, pig21 calls_eq={drec['pig21_exact_calls_match']}), k31={c31}/6 ({sp31:.2f}x vs PF2){mv_str}, exact_digests=PASS", flush=True)
        rows.append(drec)

    summary = {
        "n_donors": len(rows),
        "total_alleles": tot_alleles,
        "correct_k15": tot_correct_k15,
        "accuracy_k15_pct": round(100.0 * tot_correct_k15 / tot_alleles, 2),
        "correct_k31": tot_correct_k31,
        "accuracy_k31_pct": round(100.0 * tot_correct_k31 / tot_alleles, 2),
        "sum_k15_clade_s": round(sum(r["runs"]["k15_clade"]["total_s"] for r in rows), 3),
        "sum_k15_clade_pig21_s": round(sum(r["runs"]["k15_clade_pig21"]["total_s"] for r in rows), 3),
        "sum_k15_pf2_s": round(sum(r["runs"]["k15_pf2"]["total_s"] for r in rows), 3),
        "sum_k31_clade_s": round(sum(r["runs"]["k31_clade"]["total_s"] for r in rows), 3),
        "sum_k31_pf2_s": round(sum(r["runs"]["k31_pf2"]["total_s"] for r in rows), 3),
        "freq_start_ghz": freq0,
        "freq_end_ghz": cpu_freq_ghz(),
        "donors": rows,
    }
    summary["pooled_speedup_k15_uncap"] = round(summary["sum_k15_pf2_s"] / summary["sum_k15_clade_s"], 3)
    summary["pooled_speedup_k15_pig21"] = round(summary["sum_k15_pf2_s"] / summary["sum_k15_clade_pig21_s"], 3)
    summary["pooled_speedup_k31"] = round(summary["sum_k31_pf2_s"] / summary["sum_k31_clade_s"], 3)
    (RES / "hla_e2e_15donors.json").write_text(json.dumps(summary, indent=2))
    print(f"[SAVED] hla_e2e_15donors.json: {tot_correct_k15}/{tot_alleles} k15 ({summary['accuracy_k15_pct']}%), {tot_correct_k31}/{tot_alleles} k31 ({summary['accuracy_k31_pct']}%), pooled e2e={summary['pooled_speedup_k15_pig21']}x (k15 pig21) / {summary['pooled_speedup_k31']}x (k31)", flush=True)


def run_part2_chr21_rlzsa_and_scaling(bench_clade_bin):
    print("\n================ PART 2: chr21 Move-r locate-rlzsa + UNPROJECTED chr21 SCALING ================", flush=True)
    freq0 = cpu_freq_ghz()
    # Compile bench_mover_64_rlzsa
    rlz_src = WORK / "bench_mover_64_rlzsa.cpp"
    src_txt = (V2 / "src/bench_mover_64.cpp").read_text()
    assert "_locate_move" in src_txt
    rlz_src.write_text(src_txt.replace("_locate_move", "_locate_rlzsa"))
    rlz_bin = WORK / "bench_mover_64_rlzsa"
    # Read exact CXX_DEFINES and CXX_INCLUDES from CMake move_backend flags.make
    fm = (V2 / "build/CMakeFiles/move_backend.dir/flags.make").read_text()
    cxx_defs, cxx_incs = [], []
    for ln in fm.splitlines():
        if ln.startswith("CXX_DEFINES ="):
            cxx_defs = [t.replace('\\"', '"') for t in ln.split("=", 1)[1].strip().split()]
        elif ln.startswith("CXX_INCLUDES ="):
            cxx_incs = ln.split("=", 1)[1].strip().split()
    run_cmd(["g++", "-std=gnu++20", "-O3", "-DNDEBUG", "-march=native", "-fopenmp"] + cxx_defs + cxx_incs + [
        str(rlz_src)
    ] + move_link_libs() + ["-o", str(rlz_bin)])

    c21_fa = V2 / "work_v2/chr21_full/chr21_N100.fa"
    c21_q = V2 / "work_v2/chr21_full/chr21_holdout_50k_k31.q"
    c21_abs = V2 / "work_v2/u2_k31/absent_1m_k31.q"
    rlz_idx = WORK / "chr21_move_rlzsa.idx"
    if rlz_idx.exists() and Path(str(rlz_idx) + ".bounds64").exists():
        b_bytes = rlz_idx.stat().st_size + Path(str(rlz_idx) + ".bounds64").stat().st_size
        b_kv = {"bytes": b_bytes, "bytes_mib": round(b_bytes / 1048576.0, 4), "build_s": None, "build_rss_gib": None}
        print(f"  [REUSE] Existing chr21_move_rlzsa.idx ({b_kv['bytes_mib']:.2f} MiB)", flush=True)
    else:
        out_b, b_wall, b_rss = run_cmd(["taskset", "-c", "0", rlz_bin, "build", rlz_idx, c21_fa], measure_rss=True)
        b_kv = parse_kv([ln for ln in out_b.splitlines() if ln.startswith("MOVER64_BUILD")][0])
        b_kv["build_rss_gib"] = round(b_rss / 1048576.0, 3) if b_rss else None
    out_q, _, q_rss = run_cmd(["taskset", "-c", "0", rlz_bin, "query", rlz_idx, c21_q, c21_abs, "3"], measure_rss=True)
    l_kv = parse_kv([ln for ln in out_q.splitlines() if ln.startswith("MOVER64_LOAD")][0])
    tasks = {}
    for ln in out_q.splitlines():
        if ln.startswith("MOVER64_SUMMARY"):
            tkv = parse_kv(ln)
            tasks[tkv["task"]] = tkv
    assert tasks["locate_sorted"]["hits"] == 17338896, f"rlzsa hit count mismatch: {tasks['locate_sorted']}"
    rlz_res = {
        "build": b_kv,
        "load": l_kv,
        "query_peak_rss_mib": round(q_rss / 1024.0, 2) if q_rss else None,
        "tasks": tasks,
    }
    print(f"  [PASS] chr21 Move-r locate-rlzsa: disk={b_kv['bytes_mib']:.2f} MiB, loc_s={tasks['locate_sorted']['median_s']:.3f}s, loc_u={tasks['locate_unsorted']['median_s']:.3f}s, cnt={tasks['count']['ns_per_q']}ns, abs={tasks['absent']['ns_per_q']}ns, rss={rlz_res['query_peak_rss_mib']} MiB", flush=True)
    # Remove giant rlzsa idx after query to save /tmp space
    for p in (rlz_idx, Path(str(rlz_idx) + ".bounds64")):
        if p.exists(): p.unlink()

    # Unprojected chr21 scaling at N=10, 25, 50 (N=100 already in chr21_full_k31.json)
    mv64_bin = V2 / "build/bench_mover_64"
    bv2_bin = V2 / "build/bench_v2"
    pisc_bin = V2 / "build/piscem"
    scaling = {}
    for n in (10, 25, 50):
        sub_fa = WORK / f"chr21_N{n}.fa"
        extract_n_fasta(c21_fa, sub_fa, n)
        bp = sum(len(ln.strip()) for ln in sub_fa.open() if not ln.startswith(">"))
        rec = {"N": n, "total_bp": bp}
        # CLMT_clade k=31 w=13
        cl_p = WORK / f"chr21_N{n}_clmt.tlv4"
        o, _, rss = run_cmd(["taskset", "-c", "0", bench_clade_bin, "build", "clmt", cl_p, sub_fa, "31", "13", "23", "4096", "1"], measure_rss=True)
        kv = parse_kv([ln for ln in o.splitlines() if ln.startswith("CLADE_BUILD")][0])
        kv["build_rss_gib"] = round(rss / 1048576.0, 3) if rss else None
        rec["CLMT_clade"] = kv
        # CLMT_flat k=31 w=13
        fl_p = WORK / f"chr21_N{n}_flat.idx"
        o, _, rss = run_cmd(["taskset", "-c", "0", bv2_bin, "build", "clmt", fl_p, sub_fa, "31", "13", "23"], measure_rss=True)
        kv = parse_kv([ln for ln in o.splitlines() if ln.startswith("BUILD")][0])
        kv["disk_mib"] = round(kv["bytes"] / 1048576.0, 3)
        rec["CLMT_flat"] = kv
        # Move-r locate-move
        mv_p = WORK / f"chr21_N{n}_move.idx"
        o, _, rss = run_cmd(["taskset", "-c", "0", mv64_bin, "build", mv_p, sub_fa], measure_rss=True)
        kv = parse_kv([ln for ln in o.splitlines() if ln.startswith("MOVER64_BUILD")][0])
        kv["build_rss_gib"] = round(rss / 1048576.0, 3) if rss else None
        rec["Move_r_move"] = kv
        # piscem -k 31 -m 19 --dict sshash
        pd = WORK / f"piscem_c21_N{n}"
        pd.mkdir(exist_ok=True)
        o, dt, rss = run_cmd(["taskset", "-c", "0", pisc_bin, "build", "-s", sub_fa, "-k", "31", "-m", "19", "-t", "1", "--dict", "sshash", "--no-ec-table", "-o", pd / "idx", "-w", pd / "tmp"], measure_rss=True)
        pbytes = sum(f.stat().st_size for f in pd.glob("idx*"))
        rec["piscem_sshash"] = {"build_s": round(dt, 3), "build_rss_gib": round(rss / 1048576.0, 3) if rss else None, "bytes": pbytes, "disk_mib": round(pbytes / 1048576.0, 3)}
        # Cleanup temp binaries
        for p in (cl_p, fl_p, mv_p, Path(str(mv_p) + ".bounds64")):
            if p.exists(): p.unlink()
        print(f"  [PASS] chr21 N={n} ({bp/1e9:.3f} Gbp): CLMT_clade={rec['CLMT_clade']['bytes_mib']:.2f}, CLMT_flat={rec['CLMT_flat']['disk_mib']:.2f}, Move-r={rec['Move_r_move']['bytes_mib']:.2f}, piscem={rec['piscem_sshash']['disk_mib']:.2f} MiB", flush=True)
        scaling[f"N{n}"] = rec

    out_json = {
        "chr21_move_rlzsa": rlz_res,
        "chr21_unprojected_scaling": scaling,
        "freq_start_ghz": freq0,
        "freq_end_ghz": cpu_freq_ghz(),
    }
    (RES / "chr21_rlzsa_and_scaling.json").write_text(json.dumps(out_json, indent=2))
    print("[SAVED] chr21_rlzsa_and_scaling.json", flush=True)


def run_part3_unified_v2_receipts(bench_clade_bin):
    print("\n================ PART 3: UNIFIED ORIENTATION-COHERENT V2 RECEIPTS & HLA NA11995 ================", flush=True)
    freq0 = cpu_freq_ghz()
    res = {"freq_start_ghz": freq0}

    # 1. HLA NA11995 (50,838 queries, 75.84M hits) co-rotated Locate for CLMT_clade packed & decoded
    cl15 = WORK / "hla_k15_v2.tlv4"
    na_q = HOME / "postman_unified_20261213/HLA_inputs/NA11995.queries"
    abs15 = V2 / "work_v2/u1_k15/absent_1m_k15.q"
    hla_na = {}
    for pk in (1, 0):
        cmd_r = ["taskset", "-c", "0", bench_clade_bin, "rss", "clade", cl15, "15", na_q] + (["--packed"] if pk else [])
        o, _, rss = run_cmd(cmd_r, measure_rss=True)
        kv = parse_kv([ln for ln in o.splitlines() if ln.startswith("RSS_RUN")][0])
        kv["peak_rss_mib"] = round(rss / 1024.0, 2) if rss else None
        hla_na["packed" if pk else "decoded"] = kv
    # Also exact locate check against flat + count/absent on NA11995
    fl15 = V2 / "work_v2/u1_k15/HLA_clmt_v2.idx"
    o, _, _ = run_cmd(["taskset", "-c", "0", bench_clade_bin, "locate", cl15, fl15, "none", "15", "3", na_q, abs15])
    vln = [ln for ln in o.splitlines() if ln.startswith("LOCATE_VERIFY")][0]
    hla_na["verify"] = parse_kv(vln)
    hla_na["tasks"] = {}
    for ln in o.splitlines():
        if ln.startswith("LOCATE_SUMMARY"):
            tkv = parse_kv(ln)
            hla_na["tasks"].setdefault(tkv["task"], {})[tkv["arm"]] = tkv
    res["hla_na11995_clade"] = hla_na
    print(f"  [PASS] HLA NA11995 CLMT_clade: verify={hla_na['verify']['LOCATE_VERIFY']}, hits={hla_na['verify']['total_hits']}, packed_q={hla_na['packed']['query_s']:.3f}s (rss={hla_na['packed']['peak_rss_mib']} MiB), decoded_q={hla_na['decoded']['query_s']:.3f}s", flush=True)

    # 2. Real inversions (chr17q21.31 & chr8p23.1): CLMT_clade native, CDC_clade native, CDC_clade true majority-oriented + exact verify
    inv_res = {}
    rc_tbl = str.maketrans("ACGTacgt", "TGCAtgca")
    for loc in ("chr17q21_MAPT", "chr8p23_inv"):
        nat_fa = V2 / f"work_u3_inv/{loc}/native.fa"
        gz_fa = V2 / f"work_u3_inv/{loc}/native.fa.gz"
        maj_fa = WORK / f"{loc}_true_maj.fa"
        n_tot = 0; n_flip = 0
        with gzip.open(gz_fa, "rt") as fin, maj_fa.open("w") as fout:
            hdr = None; buf = []
            for ln in fin:
                if ln.startswith(">"):
                    if hdr is not None:
                        seq = "".join(buf)
                        m = re.search(r"p=(\d+)\s+m=(\d+)", hdr)
                        n_tot += 1
                        if m and int(m.group(2)) > int(m.group(1)):
                            seq = seq.translate(rc_tbl)[::-1]; n_flip += 1
                        fout.write(f">{hdr.split()[0]}\n{seq}\n")
                    hdr = ln[1:].strip(); buf = []
                else:
                    buf.append(ln.strip())
            if hdr is not None:
                seq = "".join(buf)
                m = re.search(r"p=(\d+)\s+m=(\d+)", hdr)
                n_tot += 1
                if m and int(m.group(2)) > int(m.group(1)):
                    seq = seq.translate(rc_tbl)[::-1]; n_flip += 1
                fout.write(f">{hdr.split()[0]}\n{seq}\n")

        lrec = {"n_total": n_tot, "n_flipped_to_maj": n_flip}
        for k, w in ((15, 4), (31, 13)):
            ktag = f"k{k}_w{w}"
            lrec[ktag] = {}
            for arm, mode, param, fa in [
                ("clmt_clade_native", "clmt", 23, nat_fa),
                ("cdc_clade_native", "cdc", 32, nat_fa),
                ("cdc_clade_true_maj", "cdc", 32, maj_fa),
            ]:
                outp = WORK / f"{loc}_{arm}_{ktag}.tlv4"
                o, _, rss = run_cmd(["taskset", "-c", "0", bench_clade_bin, "build", mode, outp, fa, str(k), str(w), str(param), "4096", "1"], measure_rss=True)
                kv = parse_kv([ln for ln in o.splitlines() if ln.startswith("CLADE_BUILD")][0])
                kv["build_rss_gib"] = round(rss / 1048576.0, 3) if rss else None
                lrec[ktag][arm] = kv
                if not (arm == "clmt_clade_native" and k == 31):
                    outp.unlink(missing_ok=True)
        # Verify exact Locate on k=31 CLMT_clade
        fl_p = WORK / f"{loc}_flat_k31.idx"
        run_cmd(["taskset", "-c", "0", V2 / "build/bench_v2", "build", "clmt", fl_p, nat_fa, "31", "13", "23"])
        q_p = V2 / f"work_v2/clade_prod/{loc}_q20k_k31.q"
        o, _, _ = run_cmd(["taskset", "-c", "0", bench_clade_bin, "locate", WORK / f"{loc}_clmt_clade_native_k31_w13.tlv4", fl_p, "none", "31", "1", q_p, V2 / "work_v2/u2_k31/absent_1m_k31.q"])
        lrec["k31_w13"]["locate_verify"] = parse_kv([ln for ln in o.splitlines() if ln.startswith("LOCATE_VERIFY")][0])
        assert lrec["k31_w13"]["locate_verify"]["LOCATE_VERIFY"] == "PASS"
        fl_p.unlink(missing_ok=True)
        (WORK / f"{loc}_clmt_clade_native_k31_w13.tlv4").unlink(missing_ok=True)
        maj_fa.unlink(missing_ok=True)
        inv_res[loc] = lrec
        print(f"  [PASS] {loc} k=31: CLMT={lrec['k31_w13']['clmt_clade_native']['bytes_mib']:.2f}, CDC_nat={lrec['k31_w13']['cdc_clade_native']['bytes_mib']:.2f}, CDC_maj={lrec['k31_w13']['cdc_clade_true_maj']['bytes_mib']:.2f} MiB (verify=PASS)", flush=True)
    res["real_inversions_v2"] = inv_res

    # 3. HLA 0% / 50% (3 seeds) / 100% orientation-flip audit + chr19 10-locus orientation audit + exact chr19 k=31 tiles
    recs = []
    with (HOME / "postman_unified_20261213/HLA_inputs/ref.fa").open() as f:
        h = None; b = []
        for ln in f:
            if ln.startswith(">"):
                if h: recs.append((h, "".join(b)))
                h = ln.strip(); b = []
            else: b.append(ln.strip())
        if h: recs.append((h, "".join(b)))
    hla_ori = {}
    for mode, seed in [("orig", -1), ("all_flip", 0), ("half_s1", 1), ("half_s2", 2), ("half_s3", 3)]:
        rng = random.Random(seed)
        fa = WORK / f"hla_{mode}.fa"
        with fa.open("w") as fo:
            for h, s in recs:
                if mode == "all_flip" or (mode.startswith("half") and rng.random() < 0.5):
                    s = s.translate(rc_tbl)[::-1]
                fo.write(f"{h}\n{s}\n")
        tl = WORK / f"hla_{mode}.tlv4"
        o, _, _ = run_cmd(["taskset", "-c", "0", bench_clade_bin, "build", "clmt", tl, fa, "15", "4", "23", "4096", "1"])
        hla_ori[mode] = parse_kv([ln for ln in o.splitlines() if ln.startswith("CLADE_BUILD")][0])
        tl.unlink(missing_ok=True); fa.unlink(missing_ok=True)

    c19_v2 = {"per_locus": []}
    for d in sorted((V2 / "data/chr19_shuffled").glob("chr19_*"), key=lambda x: int(x.name.split("_")[1])):
        rec = {"locus": d.name}
        for k, w in ((15, 4), (31, 13)):
            tl = WORK / f"{d.name}_k{k}.tlv4"
            o, _, _ = run_cmd(["taskset", "-c", "0", bench_clade_bin, "build", "clmt", tl, d / "ref.fa", str(k), str(w), "23", "4096", "1"])
            rec[f"k{k}"] = parse_kv([ln for ln in o.splitlines() if ln.startswith("CLADE_BUILD")][0])
            tl.unlink(missing_ok=True)
        # half-flip check on chr19 k=15
        c_recs = []
        with (d / "ref.fa").open() as f:
            h = None; b = []
            for ln in f:
                if ln.startswith(">"):
                    if h: c_recs.append((h, "".join(b)))
                    h = ln.strip(); b = []
                else: b.append(ln.strip())
            if h: c_recs.append((h, "".join(b)))
        rng = random.Random(1)
        fa = WORK / f"{d.name}_half.fa"
        with fa.open("w") as fo:
            for h, s in c_recs:
                if rng.random() < 0.5: s = s.translate(rc_tbl)[::-1]
                fo.write(f"{h}\n{s}\n")
        tl = WORK / f"{d.name}_half.tlv4"
        o, _, _ = run_cmd(["taskset", "-c", "0", bench_clade_bin, "build", "clmt", tl, fa, "15", "4", "23", "4096", "1"])
        rec["k15_half_flip"] = parse_kv([ln for ln in o.splitlines() if ln.startswith("CLADE_BUILD")][0])
        tl.unlink(missing_ok=True); fa.unlink(missing_ok=True)
        c19_v2["per_locus"].append(rec)

    c19_v2["total_k15_mib"] = round(sum(x["k15"]["bytes"] for x in c19_v2["per_locus"]) / 1048576.0, 4)
    c19_v2["total_k31_mib"] = round(sum(x["k31"]["bytes"] for x in c19_v2["per_locus"]) / 1048576.0, 4)
    c19_v2["total_k31_tiles"] = sum(x["k31"]["tiles"] for x in c19_v2["per_locus"])
    c19_v2["total_k15_half_flip_mib"] = round(sum(x["k15_half_flip"]["bytes"] for x in c19_v2["per_locus"]) / 1048576.0, 4)

    # 4. 4-panel composite (100 each of chr21, MHC, chr8p23, chr17q21) + separate sum under new Stage 1
    comp_fa = WORK / "comp4.fa"
    def take_n(src, n, prefix):
        out = []; cnt = 0; cur = []
        with open(src) as f:
            for ln in f:
                if ln.startswith(">"):
                    if cur:
                        out.append((f">{prefix}_{cnt}", "".join(cur))); cnt += 1
                        if cnt >= n: break
                    cur = []
                else: cur.append(ln.strip())
            if cur and cnt < n: out.append((f">{prefix}_{cnt}", "".join(cur)))
        return out
    all_c = []
    sep_mib = {}
    for nm, src in [
        ("chr21", V2 / "work_v2/chr21_full/chr21_N100.fa"),
        ("mhc", V2 / "work_mhc/N100/ref.fa"),
        ("chr8p23", V2 / "work_u3_inv/chr8p23_inv/native.fa"),
        ("chr17q21", V2 / "work_u3_inv/chr17q21_MAPT/native.fa"),
    ]:
        sub = take_n(src, 100, nm)
        all_c.extend(sub)
        sfa = WORK / f"sep_{nm}.fa"
        with sfa.open("w") as fo:
            for h, s in sub: fo.write(f"{h}\n{s}\n")
        stl = WORK / f"sep_{nm}.tlv4"
        o, _, _ = run_cmd(["taskset", "-c", "0", bench_clade_bin, "build", "clmt", stl, sfa, "31", "13", "23", "4096", "1"])
        sep_mib[nm] = parse_kv([ln for ln in o.splitlines() if ln.startswith("CLADE_BUILD")][0])
        stl.unlink(missing_ok=True); sfa.unlink(missing_ok=True)
    with comp_fa.open("w") as fo:
        for h, s in all_c: fo.write(f"{h}\n{s}\n")
    ctl = WORK / "comp4.tlv4"
    o, _, rss = run_cmd(["taskset", "-c", "0", bench_clade_bin, "build", "clmt", ctl, comp_fa, "31", "13", "23", "4096", "1"], measure_rss=True)
    comp_kv = parse_kv([ln for ln in o.splitlines() if ln.startswith("CLADE_BUILD")][0])
    comp_kv["build_rss_gib"] = round(rss / 1048576.0, 3) if rss else None
    sum_sep = sum(v["bytes"] for v in sep_mib.values()) / 1048576.0
    comp_kv["sum_separate_mib"] = round(sum_sep, 4)
    comp_kv["overhead_vs_sum_pct"] = round(100.0 * (comp_kv["bytes_mib"] - sum_sep) / sum_sep, 2)
    ctl.unlink(missing_ok=True); comp_fa.unlink(missing_ok=True)

    res["composite_4panel_v2"] = {"composite": comp_kv, "separate": sep_mib}
    res["chr19_v2"] = c19_v2
    res["freq_end_ghz"] = cpu_freq_ghz()

    ori_audit = {
        "hla_k15_clmt_clade": hla_ori,
        "chr19_k15_orig_mib": c19_v2["total_k15_mib"],
        "chr19_k15_half_flip_mib": c19_v2["total_k15_half_flip_mib"],
        "chr19_half_flip_delta_pct": round(100.0 * (c19_v2["total_k15_half_flip_mib"] - c19_v2["total_k15_mib"]) / c19_v2["total_k15_mib"], 2),
        "hla_all_flip_delta_pct": round(100.0 * (hla_ori["all_flip"]["bytes"] - hla_ori["orig"]["bytes"]) / hla_ori["orig"]["bytes"], 2),
        "hla_half_flip_delta_pct": [
            round(100.0 * (hla_ori[m]["bytes"] - hla_ori["orig"]["bytes"]) / hla_ori["orig"]["bytes"], 2)
            for m in ("half_s1", "half_s2", "half_s3")
        ],
    }
    (RES / "orientation_coherent_v2.json").write_text(json.dumps(res, indent=2))
    (RES / "layer3_orientation_audit.json").write_text(json.dumps(ori_audit, indent=2))
    print(f"[SAVED] orientation_coherent_v2.json & layer3_orientation_audit.json (comp4={comp_kv['bytes_mib']:.2f} vs sep={sum_sep:.2f} MiB, +{comp_kv['overhead_vs_sum_pct']}%, chr19_k31_tiles={c19_v2['total_k31_tiles']})", flush=True)


def main():
    # Rebuild production bench_clade with updated clade_origins.hpp
    bench_bin = WORK / "bench_clade_v2"
    run_cmd([
        "g++", "-std=c++20", "-O3", "-DNDEBUG", "-march=native",
        f"-I{V2 / 'src'}", str(V2 / "src/bench_clade.cpp"),
        str(V2 / "build/libpufferfish_fair.a"), "-lpthread", "-ldl", "-lm",
        "-o", str(bench_bin),
    ])
    if not (RES / "hla_e2e_15donors.json").exists():
        run_part1_hla_15donors(bench_bin)
    else:
        print("[SKIP] Part 1 already saved at results/hla_e2e_15donors.json", flush=True)
    if not (RES / "chr21_rlzsa_and_scaling.json").exists():
        run_part2_chr21_rlzsa_and_scaling(bench_bin)
    else:
        print("[SKIP] Part 2 already saved at results/chr21_rlzsa_and_scaling.json", flush=True)
    run_part3_unified_v2_receipts(bench_bin)
    print("\n================ ALL 3 FINAL POSTMAN BENCHMARK PARTS COMPLETE ================", flush=True)


if __name__ == "__main__":
    main()
